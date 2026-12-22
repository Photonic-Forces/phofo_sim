# Stressed strings and films

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Unterreithmeier 2010 strings

**Result: pass.** 23 modes of the seven strings within 0.04% in f and 0.5% in D_Q of the paper's beam model. Not
done: its measured points and absolute Q.

**17 November 2026.** Office desktop, 4 threads. `prestress/run_unterreithmeier_strings.py` (under a
minute), output `unterreithmeier_desktop_20261117_0849.txt` (on a workstation on 20 November,
and on 30 November: the same). The seven
silicon nitride strings of Unterreithmeier, Faust and Kotthaus, [PRL 105, 027205
(2010)](https://doi.org/10.1103/PhysRevLett.105.027205): 200 nm wide, 100 nm high, 35/n µm long, vibrating out of plane.

**The reference is the paper's model, not its measured points.** The measured frequencies and Q are only plotted
(Fig. 2) and are not digitized. The paper fits all of them with one Euler-Bernoulli beam under tension, clamped,
with E = 160 GPa, σ0 = 830 MPa and ρ = 2800 kg/m³, and says that model "excellently reproduce[s] the measured
frequencies". Its Q is that of a material that dissipates bending energy only, Q = Q_int U / U_bending, which is
our D_Q. Each string is one octant of a solid under the uniform stress σ0 along it
(`prestress=(830e6, 0, 0, 0, 0, 0)`), order 2, elements of 0.1 µm, against the beam's characteristic equation and
its D_Q = 1 / (1 − d ln ω² / d ln σ).

| length (µm) | λ | modes below 100 MHz | f (MHz), first and last | against the beam, all modes | D_Q, first and last | against the beam |
| --- | --- | --- | --- | --- | --- | --- |
| 35 | 0.011 | 9 | 7.9661, 75.3134 | +0.008% to −0.005% | 40.21, 8.44 | −0.50% to +0.06% |
| 17.5 | 0.023 | 5 | 16.3478, 86.6394 | +0.017% to −0.010% | 18.70, 6.16 | −0.50% to +0.05% |
| 11.67 | 0.034 | 3 | 25.2076, 79.0182 | +0.021% to −0.003% | 11.66, 5.95 | −0.49% to −0.07% |
| 8.75 | 0.046 | 2 | 34.6139, 71.2857 | +0.028%, +0.008% | 8.23, 5.68 | −0.44%, −0.17% |
| 7 | 0.057 | 2 | 44.6375, 93.2735 | +0.036%, −0.006% | 6.24, 4.20 | −0.38%, −0.04% |
| 5.83 | 0.069 | 1 | 55.3448 | +0.035% | 4.97 | −0.37% |
| 5 | 0.080 | 1 | 66.8068 | +0.031% | 4.10 | −0.29% |

- **23 modes, all within 0.04% in frequency and 0.5% in D_Q** of the published model. The paper's 5 to 100 MHz and
  its modes up to m = 9 are these.
- Converged: on the 8.75 µm string, order 3 and elements of 0.05 µm move f by 2e-4 and D_Q by 4e-4 (f1 +0.028% →
  +0.005% against the beam; D_Q1 −0.44% → −0.42%). What is left in D_Q, −0.3 to −0.5% for the first mode of every
  string, is the solid against the beam (the clamp, shear), not the mesh.
- **Released from a film** of σ0 / (1 − ν) = 1078 MPa with ν = 0.23 (not in the paper), the strings carry 830.4,
  831.6 and 832.8 MPa at 35, 8.75 and 5 µm: the clamps hold the ends at the film's width, more so on a short
  string. Their first modes are 0.02%, 0.08% and 0.13% above those under the uniform σ0, exactly what the beam makes
  of that much more stress.

**Not done.** The measured points of Fig. 2 against either model (to be digitized), and the absolute Q: the paper
does not print its fitted imaginary part of E.

## Reinhardt 2016 trampoline

**Result: pass.** Seven modes 0.5 to 0.8% above the paper's simulation, by one common factor, and 0.3 to 1.5% from
its measurement; the effective masses are the measured ones within 5%, but t2 (12%). The stress must be released,
and the release resolved at the fillets (order 3), or the dilution is wrong while f looks right.

**17 November 2026.** Office desktop, 4 threads with the film model.
`film/run_reinhardt2016_trampoline.py` (about five minutes; the base case 15 s), output
`reinhardt2016_desktop_20261117_0940.txt` (on a workstation on 20 November: the
same, one mesh 3 elements larger). **Rerun on 30 November 2026** with the release geometrically nonlinear, the default
since (`reinhardt2016_desktop_20261130_1541.txt`, four minutes; on the workstation
the same): the tables below are that run. Against the linear release f is
0.01 to 0.04% higher and D_Q 0.8 to 1.0% (VALIDATION.md, "Stressed films: Mindlin plates and a nonlinear release"). The
trampoline of Reinhardt, Müller, Bourassa and Sankey, [Phys. Rev. X 6, 021001
(2016)](https://doi.org/10.1103/PhysRevX.6.021001): a square window of 3 mm, a pad of 100 µm on four tethers 2.1 µm wide
along the diagonals, 80 nm of silicon nitride. The paper's finite-element model (ρ = 2700 kg/m³, E = 250 GPa, ν = 0.23,
internal stress "set to" 0.95 GPa) and its measurement agree within 1% for seven modes, printed in its Fig. 2(c) with
the measured effective masses.

What the paper leaves open, and this run chooses (the third table shows what each does):
- **The fillets** are described, not dimensioned. Here the pad's edge between two tethers is one arc tangent to
  both, 100 µm from the opposite arc: a radius of 117 µm, and a quarter of it at the window's corners.
- **The window** of 3 mm is taken as the silicon's: the film is clamped on that square, and its etched openings end
  4.6 µm inside it (the overhang of the nitride).
- **The 0.95 GPa** is taken as the stress of the film, released on the trampoline with `film.release`.

A quarter with the tethers along the mirror lines, 5,784 elements, release and modes at order 3. After the
release the tethers carry 789 MPa along them and nothing across, the pad's centre 18 MPa; the largest in-plane
displacement is 275 nm.

| mode | paper, simulated (kHz) | ours | difference | measured | difference | m_eff (ng) | measured | D_Q | measured Q / D_Q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| s1 | 40.8 | 41.01 | +0.52% | 40.9 | +0.27% | 3.99 | 4.0 | 5,970 | 7,500 |
| t1 | 128.7 | 129.62 | +0.71% | 127.4, 128.1 | +1.5% | 0.96 | 1.0 | 4,558 | 9,600 |
| a1 | 130.5 | 131.49 | +0.76% | 130.8 | +0.53% | 1.87 | 1.9 | 2,360 | 10,600 |
| s2 | 148.5 | 149.53 | +0.69% | 148.4 | +0.76% | 2.02 | 2.0 | 3,658 | 6,800 |
| t2 | 252.0 | 253.68 | +0.67% | 250.5, 250.9 | +1.2% | 1.06 | 1.2 | 3,200 | 7,200 |
| a2 | 259.8 | 261.73 | +0.74% | 259.7 | +0.78% | 1.90 | 1.9 | 1,896 | 10,000 |
| s3 | 273.7 | 275.69 | +0.73% | 273.2 | +0.91% | 1.90 | 1.9 | 3,053 | 6,500 |

- **All seven modes are 0.5 to 0.8% above the paper's simulation**, by one common factor: 1.3% in the stress,
  which the paper set by hand, or the choices below.
- **The effective masses are the measured ones** within the 10% the paper gives them, but for t2 (1.06 for
  1.2 ng, 12%).
- **The stress must be released.** With 0.95 GPa put on the film as it is, the modes are 12 to 18% high (last row
  of the third table). So this is a check of `film.release` on a real outline, to 1%.
- **The dilution has no reference here**: the paper models no Q. What it does to the measured Q: divided by our D_Q, the
  seven modes give an intrinsic Q of 6,500 to 10,600, where their own Q differ by a factor 2.4. For 80 nm of nitride the
  surface-loss rule 6900 · t / 100 nm (Villanueva and Schmid, [PRL 113, 227201
  (2014)](https://doi.org/10.1103/PhysRevLett.113.227201), as [Shin 2022](https://doi.org/10.1002/adma.202106248) uses it) gives 5,500. Consistent, not a check.
- One more mode is in the window that the paper does not list: a tether twisting about its own axis, at
  183.6 kHz with D_Q = 2.35 (on the linear release). A ribbon's twist is held by its torsional stiffness as much as by
  its tension (σ a² / 4 G h² = 1.34 for this tether: D_Q = 2.34).

**The released stress must be resolved where a tether widens**, or the dilution is wrong while the frequencies
look right (f in kHz; fillet: element size along the fillets in µm; clamp: element size at the tethers' ends in
boundary layers of 0.38 µm):

| release order | modes' order | fillet | clamp | largest (µm) | elements | s1: f | D_Q | t1: f | D_Q | a1: f | D_Q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 3 | the mesher's | 0.5 | 40 | 4,222 | 41.009 | **1,724** | 129.498 | **946** | 131.366 | **707** |
| 2 | 3 | 1 | 0.5 | 40 | 5,784 | 41.011 | 5,963 | 129.619 | 4,545 | 131.488 | 2,356 |
| 3 | 3 | the mesher's | 0.5 | 40 | 4,222 | 41.012 | 5,966 | 129.622 | 4,553 | 131.489 | 2,348 |
| 3 (the script) | 3 | 1 | 0.5 | 40 | 5,784 | 41.011 | 5,970 | 129.619 | 4,558 | 131.488 | 2,360 |
| 4 | 3 | 1 | 0.5 | 40 | 5,784 | 41.011 | 5,970 | 129.619 | 4,558 | 131.488 | 2,360 |
| 3 | 4 | 1 | 0.5 | 40 | 5,784 | 41.011 | 5,958 | 129.619 | 4,551 | 131.488 | 2,358 |
| 3 | 3 | 0.5 | 0.5 | 40 | 7,662 | 41.011 | 5,972 | 129.619 | 4,564 | 131.488 | 2,361 |
| 3 | 3 | 1 | 0.25 | 40 | 9,408 | 41.011 | 5,978 | 129.619 | 4,570 | 131.488 | 2,362 |
| 3 | 3 | 1 | 2 | 40 | 2,767 | 41.011 | 5,981 | 129.619 | 4,572 | 131.488 | 2,363 |
| 3 | 3 | 1 | 0.5 | 20 | 6,013 | 41.011 | 5,974 | 129.619 | 4,566 | 131.488 | 2,361 |
| 4 | 4 | 0.5 | 0.25 | 20 | 11,625 | 41.011 | 5,958 | 129.619 | 4,551 | 131.488 | 2,358 |

- **A second-order release on the mesher's own elements gives a third to a fifth of the dilution** (a quarter to an
  eighth on the linear release), with the frequencies off by 0.1% at most. Where the tether's edge runs into a fillet
  that release has single vertices at −586 MPa (−5 MPa when resolved); the mode bends there. Either a third-order
  release or elements of 1 µm along the fillets cures it, so `film.release` now defaults to order 3.
- With that, D_Q is converged to 0.3% and f to 1e-5 over every other refinement. The clamp's boundary layer does
  not matter here: the film at the tethers' ends hardly moves.

**What the choices do** (kHz; mean and largest difference from the paper's simulation over the seven modes):

| | s1 | t1 | a1 | s2 | t2 | a2 | s3 | mean | largest | D_Q of s1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| paper, simulated | 40.8 | 128.7 | 130.5 | 148.5 | 252.0 | 259.8 | 273.7 | | | |
| as above | 41.01 | 129.62 | 131.49 | 149.53 | 253.68 | 261.73 | 275.69 | +0.69% | 0.76% | 5,970 |
| the window is the nitride's opening (clamped 4.6 µm further out) | 40.92 | 129.20 | 131.06 | 149.07 | 252.94 | 260.89 | 274.80 | +0.38% | 0.43% | 5,993 |
| no overhang | 40.87 | 129.07 | 130.92 | 148.92 | 252.67 | 260.62 | 274.52 | +0.28% | 0.32% | 5,658 |
| pad 90 µm | 43.52 | 129.01 | 130.58 | 151.26 | 255.07 | 260.41 | 275.38 | +1.6% | 6.7% | 5,996 |
| tethers 2.5 µm | 43.34 | 129.56 | 131.36 | 151.84 | 255.07 | 261.73 | 277.03 | +1.9% | 6.2% | 6,746 |
| film stress 1.0 GPa | 42.08 | 132.99 | 134.90 | 153.41 | 260.27 | 268.53 | 282.85 | +3.3% | 3.4% | 6,228 |
| 0.95 GPa in x and y everywhere, not released | 45.57 | 151.39 | 151.43 | 168.80 | | | | +15% | 18% | 52,094 |

- The two readings of the window and the overhang move the modes by 0.3 to 0.4%; the pad and tether sizes of
  Table I are confirmed by s1 and s2, which a pad of 90 µm or tethers of 2.5 µm put 2 to 7% off.

**Not done.** The three smaller trampolines of the paper's Table I (their thickness is not given), and the second
device of 44 nm.

## Shin 2022 spiderweb

**Result: pass.** The optimised mode's f is +0.5% from the paper's simulation and +1.5% from the measurement. Its Q
is 0.98 of the simulation's and 0.94 of the measured, converged, and the same with fillets of 0.5 to 2 µm. Seven
other modes are within 1.0% in f and 11% in Q of the paper's plot. Until 30 November this was open at 0.75 of the
paper's Q: the release was linear, and released linearly the in-plane displacement of the rings is three times too
large ([Stressed films: Mindlin plates and a nonlinear
release](#stressed-films-mindlin-plates-and-a-nonlinear-release)).

**30 November 2026.** Office desktop, 4 threads. `film/run_shin2022_spiderweb.py` (sixteen minutes) with the release
geometrically nonlinear, the default since, output `shin2022_desktop_20261130_1549.txt` (on a workstation
the same but two D_Q in the fourth digit). First run on 17 November
on the linear release (`shin2022_desktop_20261117_1000.txt`); the plate-theory check and the measured Q below are from
that run. The optimised spiderweb of Shin, Cupertino, de Jong, Steeneken, Bessa and Norte, [Adv. Mater. 34, 2106248
(2022)](https://doi.org/10.1002/adma.202106248), Table I: a square web 3 mm from corner to corner in 50 nm of silicon
nitride, four radial beams, two rings of straight lateral beams (1 µm wide at 1.21 mm from the centre, 2.46 µm at 1.48
mm), fillets of 1 µm, an overhang of 2 µm; E = 250 GPa, ν = 0.23, ρ = 3100 kg/m³, film stress 1.07 GPa, intrinsic Q_0 =
3450. Every dimension is a number, and the paper's model is built as ours: plate elements, a static release, the
modes, Q_m / Q_0 = W_tension / W_bending.

A quarter, 30,112 elements of at most 1 µm (0.3 µm along the fillets), 155,283 unknowns per symmetry class, release
and modes at order 3. After the release the beams carry (MPa, along them): radial 668 inside the inner ring, 1530
between the rings and 1118 outside; the inner ring 668, the outer 823. The largest in-plane displacement is 0.77 µm
(2.2 µm released linearly).

| mode | f (kHz) | paper, simulated | difference | measured | difference | D_Q | Q = D_Q Q_0 | paper, simulated | measured |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| optimised (odd in both mirror lines) | 135.59 | 134.9 | +0.51% | 133.6 | +1.5% | 4.99×10⁵ | 1.72×10⁹ | 1.75×10⁹ | 1.82×10⁹ |
| fundamental | 83.30 | 82.6 [fig] | +0.9% | 81.8 | +1.8% | 5,465 | 1.89×10⁷ | 1.9×10⁷ [fig] | 2.8×10⁷ |

- **The optimised mode is the paper's**: the inner ring's beams move, the radial beams twist, and its dilution is 91
  times the fundamental's. **The other modes of the paper's Fig. 6B agree** as far as a plot can be read (0.5 kHz,
  20%); four modes at 135.3 kHz in which an outer-ring beam twists (D_Q = 5.9) are not in the plot.

| ours: class, f (kHz), Q | paper, simulated [fig] | f | Q |
| --- | --- | --- | --- |
| even, even: 115.61, 5.54×10⁶ | 114.8, 5×10⁶ | +0.7% | 1.11 |
| even, odd (a pair): 118.79, 1.74×10⁷ | 117.8, 1.7×10⁷ | +0.8% | 1.02 |
| even, even: 121.61, 1.28×10⁷ | 121.4, 1.3×10⁷ | +0.2% | 0.98 |
| even, odd (a pair): 122.40, 2.34×10⁷ | 122.3, 2.4×10⁷ | +0.1% | 0.98 |
| odd, odd: 123.10, 1.30×10⁸ | 122.7, 1.25×10⁸ | +0.3% | 1.04 |
| even, even: 170.41, 1.05×10⁷ | 168.8, 1.0×10⁷ | +1.0% | 1.05 |
| even, odd (a pair): 179.00, 9.9×10⁶ | 177.7, 1.0×10⁷ | +0.7% | 0.99 |

**Mesh, element orders and fillets** (fundamental and optimised mode):

| | elements | fundamental (kHz) | D_Q | optimised (kHz) | D_Q | against the paper's 5.07×10⁵ |
| --- | --- | --- | --- | --- | --- | --- |
| as above: order 3, elements of 1 µm, 0.3 µm along fillets of 1 µm | 30,112 | 83.301 | 5,465 | 135.593 | 4.990×10⁵ | 0.98 |
| elements of 2 µm / 0.5 µm | 12,043 / 121,100 | 83.301 | 5,466 / 5,469 | 135.593 | 4.990×10⁵ | |
| 0.6 / 0.15 µm along the fillets | 33,212 / 34,064 | 83.301 | 5,454 / 5,471 | 135.593 | 4.989 / 4.990×10⁵ | |
| modes at order 4 / release at order 4 | 30,112 | 83.301 | 5,472 / 5,465 | 135.593 | 4.977 / 4.990×10⁵ | |
| release at order 2 | 30,112 | 83.302 | 5,455 | 135.593 | 4.541×10⁵ | |
| fillets of 0.5 µm | | 83.218 | 6,399 | 135.481 | 4.997×10⁵ | 0.99 |
| fillets of 2 µm | | 83.456 | 4,001 | 135.844 | 4.976×10⁵ | 0.98 |
| the 3 mm run to the inner edge of the overhang | | 83.217 | 5,478 | 135.547 | 4.986×10⁵ | 0.98 |

- Converged to 0.3% in D_Q and 1e-5 in f. A second-order release costs dilution (9%), as on the trampoline.
- **The fillets set the fundamental's dilution, not the optimised mode's**: from 0.5 to 2 µm the fundamental loses
  37%, the optimised mode 0.4%. Released linearly the optimised mode lost 23%: its sensitivity to the fillets was the
  linear release's. The paper rounds "every corner at the junction of lateral and radial beams"; here the corners at
  the centre and the frame are rounded too, as its Fig. 4 suggests. Not tested: where l1 and l2 are measured to.

**On the linear release** (17 November), two checks that ruled out other causes of the 25% low Q then:

- **The plate theory is not it.** The paper's elements are Mindlin's, ours Kirchhoff's. `film/run_mindlin_check.py`
  (output `mindlin_desktop_20261117_1015.txt`) solves the same films as a Mindlin plate, a check and not part of the
  package: the dilution of both modes agrees with Kirchhoff to 0.5% (optimised 3.829×10⁵ for 3.808×10⁵), with
  fillets of 0.5 µm too; the shear holds about 1% of the elastic energy. At the lowest order the elements lock and
  the dilution comes out six times too low, so a too coarse model of this kind does not explain a Q too high. On the
  ribbon Mindlin matches the 3D solid to 0.01% in f; on the trampoline D_Q 5,925 for Kirchhoff's 5,918.
- **Against the measured Q** (Q_0 = 3450; four of the six read off Fig. 6B, to 20%): the measured Q over our D_Q was
  4,520 to 5,260 for all six modes, so one intrinsic Q of about 4,800 explained them to 8%, where the paper's
  simulation needed 3,600 for the optimised mode. Released nonlinearly the ratio is 3,650 for the optimised mode and
  4,360 to 5,120 for the other five, as for the paper's simulation: that argument fell with the linear release.

## Bereyhi 2022 tree

**Result: pass.** Nine modes 0.30% above the authors' simulated table (one factor), the effective masses equal for six
of the nine, the measured peaks within 0.7%, and the fundamental's Q 0.98 of the predicted and 1.05 of the measured.
Not understood: the effective mass of the 175 kHz mode (295 pg for 565).

**17 November 2026.** Office desktop, 4 threads. `film/run_bereyhi2022_tree.py` (five minutes),
output `bereyhi2022_desktop_20261117_1047.txt` (on a workstation on 20 November: the
same, one Q 1.129×10⁵ for 1.128×10⁵). **Rerun on 30 November 2026** with the release geometrically nonlinear, the
default since (`bereyhi2022_desktop_20261130_1545.txt`, four minutes; on the workstation
the same but one D_Q 1.129×10⁵ for 1.128×10⁵, and its corner case of 0.01 µm
converged): every frequency and effective mass the same to the digits below (one mass 383.9 for 384.0 pg), the dilutions
up to 0.1% higher (the fundamental 1.129×10⁵), the stress along the segments 794.67 to 794.74 MPa, the largest
displacement 9.0 for 12.4 nm. One convergence case (corner elements of 0.01 µm) left its mode's residual just above
1e-6, its numbers those of the others. The tables below are the run of 17 November. The binary-tree beam of Bereyhi et
al., [Nat. Commun. 13, 3097 (2022)](https://doi.org/10.1038/s41467-022-30586-z), Fig. 3: a trunk of 2000 µm and four
generations of branches (600, 360, 216, 129.6 µm) at 60°, all 2 µm wide, in 20 nm of silicon nitride; 32 tips on pads. ρ
= 3100 kg/m³, E = 250 GPa, ν = 0.23, σ_dep = 1.03 GPa, Q_int = 2600.

**The dimensions are the mask's**, from the paper's data set (BENCHMARK_DATA.md): the base length, which the paper
does not print, the junctions drawn with sharp corners, the tips clamped where they reach their pads. The script
draws the tree from these numbers; its outline has the mask's 154 vertices and its area (29,714.4 for
29,714.0 µm²). The references are the authors' own simulated table of the same data set (frequency and effective mass
of every mode; its stress is not stated), six peaks read off the measured spectrum, and the printed fundamental.

A quarter, 8,763 elements, release and modes at order 3. The release leaves 794.70 MPa along every segment of
every generation, for σ_dep (1 − ν) = 793.10: the design keeps the tension, and the 0.2% are the clamped tips.

| class | f at 1.03 GPa (kHz) | at 1.0 GPa | authors' table | difference | m_eff (pg) | authors' | measured peak | difference | D_Q | Q = D_Q Q_int |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| even, even | 82.23 | 81.03 | 80.78 | +0.31% | 226.7 | 226.7 | 81.7 | +0.65% | 1.128×10⁵ | 2.93×10⁸ |
| even, odd | 129.77 | 127.96 | 127.59 | +0.29% | 41.3 | 41.3 | | | 20.6 | 5.3×10⁴ |
| odd, even | 134.72 | 132.74 | 132.34 | +0.30% | 384.0 | 383.9 | 134.4 | +0.24% | 5.48×10⁴ | 1.42×10⁸ |
| even, even | 178.46 | 175.84 | 175.31 | +0.30% | 295.1 | 565.0 | 178.1 | +0.20% | 4.53×10⁴ | 1.18×10⁸ |
| odd, odd and even, odd | 229.29 | 225.92 | 225.25 (a pair) | +0.30% | 439.4 | 431.0 | 229.4 | −0.05% | 1.85×10⁴ | 4.8×10⁷ |
| odd, even | 241.74 | 238.19 | 237.48 | +0.30% | 243.2 | 243.2 | 241.3 | +0.18% | 3.58×10⁴ | 9.3×10⁷ |
| odd, odd | 259.54 | 255.91 | 255.17 | +0.29% | 41.3 | 41.3 | | | 20.6 | 5.3×10⁴ |
| even, even | 291.07 | 286.80 | 285.94 | +0.30% | 441.3 | 441.3 | 290.9 | +0.06% | 2.26×10⁴ | 5.9×10⁷ |

- **Every mode of the authors' table is found, and no other**: nine out-of-plane modes below 300 kHz, all
  0.29 to 0.31% above the table when solved at 1.0 GPa. One factor, so one input: 0.6% in the stress, or its
  equivalent. The table does not state its stress; at the 1.03 GPa of the paper's Methods we are 1.8% above it.
- **The effective masses are the authors' to four digits for six of the nine modes.** The degenerate pair is 2%
  apart (any mixture of the two is a mode). The mode at 175 kHz has 295.1 pg for the table's 565.0: not understood.
- **The measured peaks** are within 0.25% at 1.03 GPa, the fundamental 0.65% (0.29% against the printed 82 kHz).
- **The fundamental's Q**: D_Q = 1.128×10⁵, Q = 2.93×10⁸, for the paper's predicted 3.0×10⁸ (0.98) and measured
  2.8×10⁸ (1.05).
- The two modes of 41.3 pg (129.8 and 259.5 kHz) are the trunk twisting about its own axis, D_Q = 20.6. They are
  in the authors' table with the same mass and absent from the measured spectrum.

**Mesh, element order and the corners of the junctions** (the fundamental; release and modes at order 3 unless
said):

| | elements | f (kHz) | D_Q |
| --- | --- | --- | --- |
| as above: sharp corners, elements of 0.03 µm at them | 8,763 | 82.235 | 1.128×10⁵ |
| modes at order 4 | 8,763 | 82.235 | 1.125×10⁵ |
| release at order 4 | 8,763 | 82.235 | 1.128×10⁵ |
| release and modes at order 4 | 8,763 | 82.235 | 1.128×10⁵ |
| release at order 2 | 8,763 | 82.235 | 1.112×10⁵ |
| corner elements 0.01 µm | 9,675 | 82.235 | 1.128×10⁵ |
| corner elements 0.3 µm | 6,649 | 82.236 | 1.128×10⁵ |
| corner elements 0.3 µm, modes at order 4 | 6,649 | 82.236 | **1.078×10⁵** |
| largest element 1 µm (2 above) | 19,101 | 82.235 | 1.128×10⁵ |
| tip elements of a quarter boundary layer (half above) | 11,278 | 82.235 | 1.128×10⁵ |
| fillets of 0.25 µm | 8,078 | 82.239 | 1.128×10⁵ |
| fillets of 0.5 µm | 9,640 | 82.244 | 1.128×10⁵ |
| fillets of 1 µm | 7,038 | 82.255 | 1.128×10⁵ |
| fillets of 1 µm, release and modes at order 4 | 7,038 | 82.255 | 1.128×10⁵ |

- **Converged to 0.3%**, and **the rounding of the corners does not matter** here: 0 to 1 µm give the same
  dilution. Unlike the spiderweb, where the fillets set it; in a tree the junctions hardly move.
- The sharp corners still need fine elements: with 0.3 µm at them, modes of order 4 lose 4% of the dilution
  (order 3 does not show it). The release has a stress singularity at each re-entrant corner (and at the corners
  of the clamped tips: up to 6.8 GPa at single vertices, −0.3 GPa beside them).
- A second-order release costs 1.4% here.

**So**: the film model reproduces the authors' simulation of this device in frequency (0.3%), effective mass and
the fundamental's Q (2%), from the mask and the paper's constants, with nothing chosen but the reading of the pad's
edge as the clamp. Not checked: the Q of the other eight modes (the paper gives none), and the paper's other trees.

## Stressed films: Mindlin plates and a nonlinear release

**Result: the nonlinear release explains the spiderweb; Mindlin plates change little.** Released geometrically
nonlinearly, the spiderweb's optimised mode has D_Q 4.99×10⁵ (Mindlin 5.02×10⁵), 0.98 of the paper's 5.07×10⁵ in
place of 0.75. The release's stress along the beams moves by 0.2% at most, and the frequencies by 0.1%. On the
trampoline the nonlinear release raises D_Q by 0.8 to 1.0% and on the tree by under 0.1%. Mindlin plates move f by
under 0.01% and D_Q by under 0.6% on all three, but take the ribbon from +0.10% in f to +0.008%. Both are in the
package: `film.release` is nonlinear by default since this check (`nonlinear=False`: the linear release), and
`film.solve(..., plate="mindlin")` is an option, off by default.

**30 November 2026.** Office desktop, 4 threads, with `film.release(nonlinear=)` and
`plate="mindlin"`. `film/run_film_nonlinear_check.py` (five minutes), output
`film_nonlinear_desktop_20261130_1535.txt` (on a workstation, with part 5,
26 minutes: the same but in the last printed digit, a few D_Q and ratios,
1.3094 for 1.3095); a first form of the script with the release and the plate of its own gave the same numbers, to the
last digit but one Mindlin D_Q (5.019 for 5.018×10⁵). The films of the three papers above are a few tenths of a percent
high in f against the papers' finite-element models, and the spiderweb's optimised mode has 0.75 of its dilution. Those
models use Mindlin plate elements and, as a rule, a geometrically nonlinear stationary step; `film.release` was linear
and `film.solve` a Kirchhoff plate. The script tries both on the meshes of the device scripts:

- **The nonlinear release** (`film/release.py`): the in-plane displacement minimizes ½ E : Q : E + σ0 : E with the
  Green-Lagrange strain E = ½ (Fᵀ F − I) in the plane, by Newton's method from the linear release (3 to 4 steps to
  1e-11). Its second Piola-Kirchhoff stress S = σ0 + Q : E is the modes' prestress: for a flat film that is the exact
  linearization of the out-of-plane motion on the shape before release (Green-Lagrange's ½ ∂_a w ∂_b w). Left out: the
  bending stiffness of the stretched film, a change of order the strain (4e-3).
- **The Mindlin plate** (`film/modes.py`), that of `film/run_mindlin_check.py` (w of order 3, θ of order 2;
  "Shin 2022 spiderweb").

| | f, linear release | nonlinear | f moved | D_Q, linear release | nonlinear | Mindlin, linear | Mindlin, nonlinear |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ribbon, mode 1, against the beam | +0.098% | +0.098% | 0 | −0.26% | −0.26% | f +0.008%, D_Q −0.29% | the same |
| trampoline s1 (kHz) | 41.007 | 41.011 | +0.009% | 5,918 | 5,970 | 5,925 | 5,977 |
| trampoline, all seven modes | | | +0.009 to +0.040% | | | +0.76 to +1.05% | |
| tree at 1.0 GPa, fundamental (kHz) | 81.028 | 81.028 | −0.001% | 1.111×10⁵ | 1.112×10⁵ | 1.108×10⁵ | 1.109×10⁵ |
| tree, all nine modes | | | within 0.001% | | | within 0.08% | |
| spiderweb, fundamental (kHz) | 83.288 | 83.301 | +0.016% | 5,322 | 5,465 | 5,339 | 5,483 |
| spiderweb, optimised (kHz) | 135.489 | 135.593 | +0.077% | 3.808×10⁵ | **4.990×10⁵** | 3.829×10⁵ | **5.019×10⁵** |

- **The ribbon and the tree do not move**: a clamped string and a tree whose junctions the design holds still
  have nothing to rotate. The tree's effective masses are unchanged too (the 175 kHz mode stays at 295.1 pg).
- **The spiderweb's optimised mode gains 31% in dilution** while the stress along every beam moves by 0.2% at
  most (radial 666.9 → 667.9, 1532.9 → 1529.9, 1119.4 → 1118.5 MPa; rings 666.5 → 667.5 and 822.8). What moves
  is the shape: the largest in-plane displacement falls from 2.21 to 0.77 µm. Released linearly, the rings are
  pulled sideways at their junctions and held only by their bending in the plane; released nonlinearly, their
  tension holds them, as a pulled string's does. The stress at the junctions, where the optimised mode bends,
  changes with it. The trampoline's largest displacement is 275 nm either way, the tree's 12.4 → 9.0 nm.
- **Not the mesh** (part 5 of the script, `film_nonlinear_5_desktop_20261130_1637.txt`, fifteen minutes; the
  optimised mode, linear → nonlinear D_Q): elements of 0.15 µm along the fillets 3.809 → 4.990×10⁵, the release
  at order 4 3.808 → 4.990×10⁵, the modes at order 4 3.801 → 4.978×10⁵.
  **It grows with the stress**, as a geometric nonlinearity does: the ratio is 1.024, 1.087 and 1.310 at 0.25,
  0.5 and 1 of the film stress (about as its square); the fundamental's 1.007, 1.014 and 1.027 (as the stress).
- **Every mode of the paper's Fig. 6B** on the nonlinear release (Kirchhoff, Q = D_Q × 3450), against the plot:

| class, f (kHz) | Q, linear release | nonlinear | paper, simulated [fig] | nonlinear / paper |
| --- | --- | --- | --- | --- |
| even, even: 83.30 (fundamental) | 1.84×10⁷ | 1.89×10⁷ | 1.9×10⁷ | 0.99 |
| even, even: 115.61 | 5.35×10⁶ | 5.54×10⁶ | 5×10⁶ | 1.11 |
| even, odd (a pair): 118.79 | 1.69×10⁷ | 1.74×10⁷ | 1.7×10⁷ | 1.02 |
| even, even: 121.61 | 1.26×10⁷ | 1.28×10⁷ | 1.3×10⁷ | 0.98 |
| even, odd (a pair): 122.40 | 2.28×10⁷ | 2.34×10⁷ | 2.4×10⁷ | 0.98 |
| odd, odd: 123.10 | 1.09×10⁸ | 1.30×10⁸ | 1.25×10⁸ | 1.04 |
| odd, odd: 135.59 (optimised) | 1.31×10⁹ | 1.72×10⁹ | 1.75×10⁹ | 0.98 |
| even, even: 170.41 | 1.03×10⁷ | 1.05×10⁷ | 1.0×10⁷ | 1.05 |
| even, odd (a pair): 179.00 | 9.5×10⁶ | 9.9×10⁶ | 1.0×10⁷ | 0.99 |

- The two modes odd in both mirror lines gain 20 and 31%, the others 1 to 4%: all nine are now within 11% of the
  paper's plot, seven within 5%.
- **Against the measured Q** the picture of "Shin 2022 spiderweb" turns: measured Q over our D_Q is now 3,650 for
  the optimised mode and 4,360 to 5,120 for the other five measured ones, as for the paper's simulation (3,600 and
  4,500 to 5,100). One intrinsic Q no longer fits all six; the optimised mode is the one below the others.

**Mindlin plates**: they do not reduce any error of these devices beyond 0.6%, so they are an option and not the
default (`plate="mindlin"`; about twice the unknowns, and on these films 0.6 times the time). What they do improve, f of
a ribbon two thicknesses wide (+0.10% → +0.008%, the 3D solid +0.016%), is within the pass already. Plate elements do
not apply to the stressed devices modelled as solids (the strings of Unterreithmeier 2010, the zippers, [La Gala 2022](https://doi.org/10.1088/1361-6463/ac569d)):
there the solid is the reference a plate would be checked against.

**The device scripts on the nonlinear default** (30 November, office desktop, 4 threads, 25 minutes for all
four): "Thin films against exact answers", "Reinhardt 2016 trampoline", "Shin 2022 spiderweb" and "Bereyhi 2022
tree" give the new numbers. On the spiderweb the optimised mode's dilution no longer depends on the fillets
(4.976 to 4.997×10⁵ from fillets of 2 to 0.5 µm, where the linear release gave 3.25 to 4.21×10⁵), and a
second-order release costs 9% of it.

**Not done.** The bending stiffness of the stretched film; which of the spiderweb's junctions the gain comes from;
the device runs on a workstation.

## Iwase 2012 beams past buckling

**Result: explained.** Released geometrically nonlinearly from −380 MPa of buried oxide beyond their ends, with no
stress in the device layer, Iwase's doubly clamped SOI beams buckle within 1 to 10% of what they measured from 30 to
100 µm (1.05 against 1.03 µm at 100 µm; all 11 lengths on a workstation). Shorter beams come out too high: +24% at 20 µm, +57%
at 10 µm and 4.4 times at 4 µm, where their beam has barely buckled (0.07 µm). Most of that is the overhang over the
undercut lifting with the beam (0.29 of our 0.32 µm at 4 µm). The paper does not say from where its profilometer
measures; above the beam's own ends ours is within 8% from 20 µm up and below theirs for the shorter beams. Not the
numerics: two elements through the device layer give the same buckle, and under Iwase's own mechanism, a uniform stress
of the device layer, the release follows Euler's post-buckling with one effective length at every beam, just past the
onset included. What their wafer has that this model has not (the oxide's stress, a stress of the device layer of its
own, its undercut) is not fitted.

**1 December 2026.** Office desktop, 4 threads. `prestress/run_iwase_buckles.py` (8 minutes
for five beams), output `iwase_buckles_desktop_20261201_1225.txt`; with `--lengths 10 --across 2`
`..._lengths10_across2_desktop_20261201_1234.txt`, with `--lengths 10 20 40 100 --oxide 0 --device -30`
`..._oxide0_device-30_desktop_20261201_1236.txt`. Iwase et al., [J. Micromech. Microeng. 22, 065028
(2012)](https://doi.org/10.1088/0960-1317/22/6/065028): 220 nm of silicon on 2 µm of buried oxide, released in HF
vapour; 11 beams drawn 4 to 100 µm long, clamped straight into the bulk, all buckled, up (11) or down (9), measured
with a 3D optical profilometer. They fit the buckles as beams under a uniform 39 MPa with an effective length of the
drawn length plus 23 µm. **Compared by drawn length**: Fig. 2b plots its beams at drawn + 28.3 µm (read off by marker
colour), not + 23, which put an earlier version of this entry off by about 5 µm. The model is notebook 10's ("Pushed
together"): a quarter of one beam 3 µm wide, undercut 11.5 µm, cubic silicon with [110] along the beam, smoke, one
element through the device layer, order 2; the oxide at −380 MPa before release (La Gala's fit at a 4 µm undercut).
The lift is |u_z| at the beam's centre; "above its ends" subtracts |u_z| at the beam's end.

| drawn length | buckle | linear release | the beam's end | above its ends | σ_xx in the beam, linear → nonlinear | Newton steps (load steps), time | Iwase up / down | buckle against the mean | above its ends, against it |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 4 µm | 0.321 µm | 0.034 µm | 0.285 µm | 0.035 µm | −308 → −194 MPa | 26 (4), 48 s | 0.073 / – | ×4.4 | −52% |
| 10 µm | 0.393 µm | 0.036 µm | 0.222 µm | 0.171 µm | −216 → −108 MPa | 27 (4), 52 s | 0.251 / – | +57% | −32% |
| 20 µm | 0.502 µm | 0.039 µm | 0.129 µm | 0.373 µm | −145 → −43 MPa | 34 (4), 70 s | 0.432 / 0.376 | +24% | −8% |
| 40 µm | 0.676 µm | 0.045 µm | 0.071 µm | 0.605 µm | −87 → −13 MPa | 33 (4), 94 s | 0.651 / 0.606 | +8% | −4% |
| 100 µm | 1.051 µm | 0.065 µm | 0.042 µm | 1.010 µm | −40 → −2.4 MPa | 48 (6), 212 s | 1.068 / 0.996 | +2% | −2% |

- **Long beams: the size is the oxide's.** From 40 µm up the buckle is within 2 to 8% of the mean of their up and
  down buckles (which differ by up to 0.09 µm), with nothing fitted. Every shape is stable.
- **Short beams: too high, and mostly the overhangs.** The oxide pushes the beam's ends in by about a fixed amount
  (13.7 to 13.9 nm whatever the length), so a shorter beam takes more strain, and the overhangs, which buckle with the
  beam, lift: 0.29 µm at the end of the 4 µm beam, 0.04 µm at 100 µm. Measured from the beam's own ends ours is
  within 8% from 20 µm up and below theirs for the short beams, so these bound their measurement from both sides.
- **Not the mesh**: two elements through the device layer give the 10 µm buckle to 0.3 nm.
- **Not the solver near the onset.** Under Iwase's own mechanism, the device layer at −30 MPa and no oxide stress, the
  buckles follow Euler's post-buckling, δ = 2 √(σ/E l²/π² − t²/3), with one effective length: l_eff = drawn + 13.0,
  15.1 and 12.8 µm at 20, 40 and 100 µm, the 10 µm beam below its onset, as it should be.
- **No single stress in the beam**: past buckling it keeps only what holds its buckle, −194 MPa at 4 µm to −2.4 MPa at
  100 µm. Iwase's 39 MPa is a parameter of their beam model.

**2 and 3 December 2026, a workstation.** The test suite passes there but for the three tests that
render 3D. **All 11 lengths**: the desktop's five to the printed
digits, and against Iwase's mean +10% at 30 µm, +1 to +8% from 40 to 100 µm; above the beam's ends −7 to −2%. Two
elements through the device layer at 10, 40 and 100 µm (1.11M unknowns at 100 µm): the lifts to 0.4 nm. Iwase's own
mechanism: l_eff = drawn + 13.0, 15.1 and 13.5 µm.

**The speed of the nonlinear release**, the 40 and 100 µm beams with three versions of the code, the same shape
from all three: full Newton (a factorization per step, a load ramp from zero), modified Newton, and arc length (with the
start past the onset).

| version | 40 µm, 4 / 32 threads | 100 µm, 4 / 32 threads | Newton steps (load steps) at 100 µm |
| --- | --- | --- | --- |
| full Newton | 527 / 481 s | 971 / 1134 s | 91 (15) |
| modified Newton | 274 / 250 s | 761 / 1016 s | 170 (26) |
| arc length | 162 / 133 s | 336 / 325 s | 48 (6) |

Together 2.9 to 3.6 times faster; at 0.1 to 0.2M unknowns 32 threads are no faster than 4. Some solves near the full
load leave residuals of 1 to 6e-8 without perturbed pivots; Newton converges through them.

**One input at a time**, lift against Iwase's mean:

| | 10 µm | 20 µm | 40 µm | 70 µm | 100 µm |
| --- | --- | --- | --- | --- | --- |
| as above: oxide −380 MPa, device 0, undercut 11.5 µm | +57% | +24% | +8% | +1% | +2% |
| oxide −300 MPa | +23% | +4% | −7% | −12% | −10% |
| oxide −460 MPa | +84% | +42% | +21% | +12% | +13% |
| device layer −20 MPa | +85% | +44% | +26% | +22% | +29% |
| device layer −40 MPa | +111% | +64% | +43% | +41% | +51% |
| undercut 8 µm | +54% | +26% | +10% | +3% | +5% |
| undercut 13 µm | +50% | +20% | +5% | −2% | −1% |

- **The oxide's stress scales every buckle**, so the long beams pin it near −380 MPa. **A stress of the device layer
  adds most to the long beams**: Iwase's 30 to 39 MPa on top of the oxide is ruled out. **The undercut hardly
  matters** from 8 to 13 µm.
- **No one input brings the short beams down without the long ones**; their overhangs and where the profilometer
  measures from remain the explanation. Not done: a fit of all three inputs to the 20 points, a row of beams, their
  measured profiles.

## Solving on the released shape

**Result: pass against exact answers.** `released.shape()` (`physics/mechanics/shape.py`) moves the mesh to the
released shape for every solve inside it, mechanical or optical. How it does it:

- the solids move by the release's displacement;
- the air and any PML follow by a Laplace extension of it: zero on the model's outside, the component normal to a
  mirror plane zero on it, periodic across a cell's faces;
- it refuses a shape on which an element folds over.

A ModeSet solved inside it records the release in `parameters["shape"]`.

Before this, every solve after a release was on the drawn shape: the geometric stiffness of the released stress was
added to the drawn geometry. That is exact to first order in the displacement, but wrong where the release moves the
structure by its thickness (a sagging drum), past buckling, or for the light where a gap changes by a fair part of
itself.

**Against exact answers** (`tests/test_released_shape.py`, 5 tests, 7 s). The test object is a free block that a
cooldown shrinks by 2%, which leaves it stress-free:

- its mechanical frequencies on the released shape are the drawn ones times 1/(1 − 0.02) to 1e-6, alone and in a
  box of air;
- its volume inside `shape()` is (1 − 0.02)³ of the drawn volume, and the drawn volume again afterwards;
- in a closed box of air its optical modes agree to 2e-5 with those of a block drawn 2% smaller in the same box and
  meshed on its own. On the unmoved mesh they are 1.6% off;
- the air at the box's outside and the mirror planes' normal components stay put;
- growing the block into 50 nm of air (scale −4) folds the mesh and is refused.

**What it changes.**

On the stepped NIST drum (Lecocq 2015's design, "Cooldown stress" below), which the nonlinear release lets sag 178 nm, twice its thickness, the fundamental is 10.3 MHz on the released shape against 11.5 MHz on the drawn one (−10%). The released-shape values converge to about 2% as the mesh is refined: 11.7, 10.7, 10.5 and 10.3 MHz, from order 2 at 0.25 µm to order 3 at 0.15 µm.

**Earlier results it touches** (not yet rerun on the released shape):

- The zipper oxide release (a separate script, not included): Δgap about ±175 nm on a 200 nm gap, past
  buckling. Its post-release in-plane frequencies were on the drawn shape.
- Any g0 or optical mode of a released structure whose gaps change by a fair part of themselves.
- The tensioned SiN strings and membranes are not affected: their releases shrink them in their plane by much less
  than any dimension.

**Not checked**:

- periodic cells;
- a mesh whose curving was straightened in places (`mesh.straightened`), where the release's deformation is added
  to the mesh's own;
- the stress: the prestress stays the release's own (for the nonlinear release the second Piola-Kirchhoff stress in
  the drawn axes), an error of order the release's strain and rotation (1e-3 to 1e-2).

## Cooldown stress: aluminium and oxide on silicon

**Result: pass against exact answers and Pla 2018's model; Conti 2024's model in shape, not in size; the
measured drum tension of Youssefi 2025 within 22%, explained; the NIST drums' higher modes within 2.2%, and
the tension each keeps, 21 to 71% of a flat clamp's, reported.** A cooldown (`mechanics.Cooldown`, passed to
`mechanics.release`) puts down each film at its own stress-free temperature and cools everything to the measuring
temperature. Each film carries the eigenstrain ∫(α_film − α_Si) dT, in the frame of the silicon substrate. Films put
down one after another are solved in stages (oxide from 1223 K, then metal from 573 K, ...). A film not yet put down
is present at 1e-8 of its stiffness, and its stress counts only the displacement after it is put down.

**What is checked against exact answers** (`tests/test_cooldown.py`, 11 tests, 10 s):

- a free block: no stress, u = ε* x;
- a Timoshenko bilayer: within 2%;
- a uniform periodic stack, staged and not: exactly −E/(1 − ν) ε* in the plane;
- a film put down on an already bent strip with no mismatch of its own: under 1e-6 of the scale staged, and over 5%
  unstaged;
- a patterned prism stack (`mesh.film.extrude_stack` with outline faces per layer) against tetrahedra: within 1%;
- the record round trip.

**The expansion data** (`materials`), as ΔL/L₂₉₃ between 293 K and 4 K, all against their sources to the printed
digits:

| material | source | 293 → 4 K | 293 → 573 K |
| --- | --- | --- | --- |
| Si | `silicon_expansions` ([Middelmann 2015](https://doi.org/10.1103/PhysRevB.92.174113)) | −0.0215% | +0.093% |
| Al | NBS Monograph 29 below 293 K, TPRC vol. 12 1R above | −0.415% | +0.710% |
| Au, Nb, Ti | TPRC vol. 12 19R, 35R, 57R | −0.327%, −0.147%, −0.153% | +0.420%, +0.211%, +0.264% |
| SiO2 (type II, 1300 K) | TPRC vol. 13 76R; [Gibbons 1959](https://doi.org/10.1016/0022-3697%2859%2990221-5) below 80 K | +0.0047% | +0.017% |

Fused silica below 200 K varies from glass to glass by up to 6e-5 (type II from 1900 K: +0.011% from 293 to 4 K).
Against silicon's contraction this is a few % of a thermal oxide's mismatch, 3.52e-3 from 1223 to 3 K.

**Pla 2018** ([Phys. Rev. Applied 9, 044014](https://doi.org/10.1103/PhysRevApplied.9.044014); `benchmarks.pla2018`).
The setup:

- a 5 µm × 50 nm Al wire along [110] on Si, cooled from 293 K to 20 mK, in plane strain;
- against their simulated strain under the wire (Fig. 10: ε_⊥, ε_zz, |ε_⊥z| at 0 to 5 µm from its centre, 0.1 to 0.6 µm
  deep, read off to ±0.06e-4).

Smoke run: 81k tetrahedra, 350k unknowns, 15 s at 4 threads. All 39 points are within their tolerances: 35% of their
value plus the reading under the wire and away from it, 70% within 0.6 µm of its edge.

- Ours is larger near the surface: 15% under the centre at 0.1 µm and 35% at 4 µm out. At 0.6 µm under the centre it
  is within 2%.
- A least-squares scale of ours over theirs is 1.075, over the points read to ±0.1e-4.
- Next to the edge, the points differ by up to 70% (ε_⊥ at 2 µm, 0.3 µm deep). Their figure puts the edge at 2.41 µm,
  not 2.5, and the field changes there over tenths of a µm.
- The strain along the wire is 7e-8, 1e-3 of the strain: plane strain holds.

Their Al constants, substrate size and conditions are not given. The likeliest reason for the difference near the
surface is the film's E (bulk 70 GPa here).

**Conti 2024** ([arXiv 2408.17382](https://arxiv.org/abs/2408.17382); `benchmarks.conti2024`). The setup:

- the 20 µm gap between two 50 × 10 µm, 30 nm Al contacts on 11 nm of thermal oxide on Si, cooled to 3 K;
- σ_v at the donors' depth (150 nm), along the line between the contacts and across the gap;
- a quarter model in prisms (the Al on the contacts' and leads' outline faces only), 18k prisms and 219k unknowns,
  two releases in 54 s.

The results:

- **The shape** of their simulated map (Fig. 4b), σ_v over its value at the centre, is within 9% at all 11 points up to
  8 µm across the gap, and 25% at 9 µm, 1 µm from the contact. There σ_v rises by about 3 centre values per µm, so the
  figure's position counts. A mesh of 605k unknowns gives the same to 2% (4% at 9 µm).
- **The size does not follow** from their stated process: Al stress-free at 573 K (300 °C evaporation), linear
  elastic, gives 3.3 times their σ_v, the same factor along both lines. It puts 1.1 GPa in the Al, far above a thin
  film's yield stress. With the Al stress-free at room temperature, σ_v is 1.29 times theirs (theirs is 0.78 of
  ours) and within 6% of the measured at the centre (13% at x = 20 µm), and the Al carries 0.42 GPa. Their model
  stated neither its constants nor any plasticity. Its Methods only say the expansion was integrated from the
  fabrication temperatures down to 3 K.
- **What their size means** (smoke, 17 December 2026; the oxide alone, Al at 3 K, and Al from 573 and 293 K). σ_v at
  the centre is linear in the Al's stress, 2.55e-3 of it in both cooldowns, and the oxide over all the silicon adds
  nothing there. So their map's 0.84 MPa is the Al carrying 0.33 GPa at 3 K, and the measured 1.02 MPa is 0.40 GPa.
  Linear-elastic, that is Al stress-free at 249 K and 282 K. Al put down at 573 K that yields at 0.33 to 0.40 GPa
  while it cools would give either, with the same shape. For 30 nm of Al at 3 K that is a plausible flow stress,
  but neither paper measured it. That the film relaxed is our reading, not theirs.

The oxide, over all the silicon, carries −306 MPa in its plane. Whether theirs was patterned is not stated (not
checked here).

**Youssefi 2025** ([arXiv 2501.03211](https://arxiv.org/abs/2501.03211); `benchmarks.youssefi2025`). The setup:

- a 200 nm Al drum clamped at the rim of a trench in Si, cooled from 293 K to 10 mK;
- its fundamental mode on the released stress.

Full run (R = 60, 70, 80, 100 µm, at most 35k unknowns):

- **Against exact answers**: the stress is within 0.4 to 0.6% of −E/(1 − ν) ε* = 425 MPa. The excess is the clamp
  holding the rim's thinning, a boundary layer the prisms don't resolve. The fundamental is 1.0 to 1.7% above the
  membrane of that stress, as the rim's bending gives, falling as 1/R. f R is constant to 0.8%.
- **Against the measured**: the drums' tension fitted over the radii is 350 MPa ± 10%, ours 427 MPa (+22%). The
  70 µm drums average 2.0 MHz, ours 2.21 MHz (+10%).
- **Their estimate** (SI Eq. 1, E ε* without 1/(1 − ν)) gives 276 MPa. An evaporated film's E 17% below the bulk's
  (58 GPa) would give the measured. Their films' room-temperature stress, "minor tensile", is not given. Both are
  left out.

**The NIST drums** (`benchmarks.nist_drums`). The group's sputtered Al vacuum-gap drums on sapphire: Teufel
2011 ([Nature 471, 204](https://doi.org/10.1038/nature09898); [Nature 475, 359](https://doi.org/10.1038/nature10261)),
Palomaki 2013 ([Nature 495, 210](https://doi.org/10.1038/nature11915)), Lecocq 2015 ([Nat. Phys. 11,
635](https://doi.org/10.1038/nphys3365)) and Peterson 2019 ([PRL 123, 247701](https://doi.org/10.1103/PhysRevLett.123.247701)).

The model: each drum a clamped disk 100 nm thick, cooled from 293 K to its measuring temperature on c-plane sapphire
(`Cooldown(substrate="sapphire")`, White & Roberts, High Temp.-High Press. 15, 321 (1983)), its flexural modes solved on the released stress. Then the
factor on that stress that gives the measured fundamental, the rim's bending included (`Release.scaled`). Full run:
five drums, 87 s.

- **Against exact answers**: the released stress is within 0.4 to 0.5% of the biaxial 383 MPa.
- **Peterson's next four modes**, with the tension fitted to its 9.70 MHz fundamental: within 0.6 to 2.2% of the
  modes read off its Fig. 5. The (0,2) mode is 2.417 times the fundamental, against 2.444 measured and a membrane's
  2.295; the (2,1) mode is 2.230, against 2.217 and 2.136. The plate's bending under tension is what brings the
  membrane's ratios up to the measured ones. The (1,1) pair, 1.624 here, is split in theirs (1.599 and 1.660), from
  the lead and the ring of holes.
- **The tension each drum keeps**: the flat clamp's cooldown would put 20.6 MHz on the 15 µm drums, 18.6 on Lecocq's
  and 15.2 on Peterson's. To match the measured frequencies they keep 21 to 22% of its tension (81 to 85 MPa) at
  15 µm, 71% (274 MPa) in Lecocq's and 38% (146 MPa) in Peterson's. Lecocq's stated 320 MPa is the membrane formula
  for its 15.9 MHz (317 MPa); with the bending, 274 MPa gives the same frequency.

What lowers the tension differs from design to design. Their clamp steps 200 to 300 nm down to the sapphire, in some
designs as a perforated ring, and is compliant. The film's room-temperature stress and its E are not given. [Kotler
2021](https://doi.org/10.1126/science.abf2998) (SM 3.1) finds the gap after cooldown "can be very different" between drum designs. The gap closing from 200 nm
to 35 to 50 nm when cold ([Cicak 2010](https://doi.org/10.1063/1.3304168), Lecocq 2015, Kotler 2021) is not in the benchmark: it needs the clamp's
shape, which no paper gives in full.

**The stepped drum** (`nist_drums.stepped_drum`, desktop, 16 December 2026). The clamp as the micrographs show it
(Lecocq 2015 SI Fig. S6c, e; Teufel 2011b Fig. 1a; `nist_drums.Clamp`): the plate over a 100 nm bottom plate and a
200 nm sacrificial layer, an inner step at 0.72 of the radius, an annulus, an outer step down to the sapphire, a
3.4 µm flange cut by four 2.75 µm slots; a quarter, 14–16k tetrahedra at 0.2 µm, order 3. Cooled on sapphire with
the nonlinear release (it sags 150–195 nm, past its thickness), the gap over the bottom plate as a capacitor sees it,
the fundamental on the released shape (`Release.shape()`; 7–12% below the drawn shape's). Unknown: the film's
thickness on the slopes over its thickness on the flats (coverage), the slopes' angle (45° here; 70° gives about
coverage + 0.2) and the film's room-temperature stress. The gap and the frequency pull these apart: a thicker
sidewall stiffens the clamp (the gap opens, f rises), a tensile film tightens the plate (f rises, the gap closes):

| | coverage | film at 293 K | gap, cold | fundamental | tension over the bottom plate |
| --- | --- | --- | --- | --- | --- |
| Lecocq 2015 (r 8.25 µm, 25 mK) | 0.92 | +245 MPa | 40.0 nm (40) | 15.91 MHz (15.9) | 280 MPa |
| Teufel 2011a (r 7.5 µm, 40 mK) | 0.71 | −58 MPa | 50.0 nm (about 50) | 10.70 MHz (10.69) | 93 MPa |
| Teufel at Lecocq's | 0.92 | +245 MPa | 42.4 nm | 16.96 MHz | |

Interpolated in a 3 × 4 sweep of coverage (0.6, 0.8, 1.0) and film stress (0 to 300 MPa; −200 to 100 for Teufel).
Each drum has a pair that gives both of its numbers, and the tension it leaves is what the flat clamp's fit asks for
(274 and 81–85 MPa above). One clamp and film do not fit both: Teufel's is compressive, Lecocq's tensile, 300 MPa
apart, as the different sacrificial layers and sputtering of the two generations might give; nothing published says.
A fit, not a test: two unknowns for two numbers each.

Run finer on a workstation (17 December 2026, 81 min),
order 3, the two fitted points:

| | 0.2 µm | 0.14 µm | 0.1 µm (55–63k tetrahedra) | measured |
| --- | --- | --- | --- | --- |
| Lecocq: fundamental, gap, tension | 15.943 MHz, 40.34 nm, 279.9 MPa | 15.870, 40.13, 277.4 | 15.857, 40.07, 277.0 | 15.9 MHz, 40 nm |
| Teufel: fundamental, gap, tension | 10.754 MHz, 50.00 nm, 93.1 MPa | 10.615, 49.65, 90.4 | 10.590, 49.54, 89.9 | 10.69 MHz, about 50 nm |

The fits, made at 0.2 µm, hold: on the finest mesh Lecocq is 0.3% and Teufel 0.9% low, the gaps within 0.5 nm. The
fundamental moves 0.1% (Lecocq) and 0.2% (Teufel) from 0.14 to 0.1 µm; the sweep's 0.2 µm is good to 0.5% and 1.5%.

**Not modelled**:

- C(T): Al's E is 11% higher at 4 K (`electrode_metal(temperature="4K")`), Si's 1 to 2%;
- plasticity: any film whose linear stress passes 100 to 300 MPa is an upper bound;
- grain boundaries and texture;
- thermal histories that do not fall monotonically.

**Full levels** (a workstation, 16 December 2026): all four pass.

- **Youssefi 2025** (37 s): σ_rr 0.4–0.6% above the exact biaxial 424.7 MPa at R = 60–100 µm; the fundamentals
  1.0–1.7% above the membrane's; f R constant to 0.8%.
- **NIST drums** (209 s): as on the desktop to every digit. The secant that fits the kept tension put the
  eigensolver's shift on the fundamental, and its factorization was then nearly singular (residual 3e-5, the second
  mode unconverged and unused); the shift is now 20% below it.
- **Conti 2024** (286 s, 605k unknowns): the shape within 0.6–6.6% at every point but 9 µm (−28%, at the contact's
  edge); from Al stress-free at 293 K within 3–12% of the measured; from 573 K 3.3× their model, 2.7× the measured.
  The full mesh gives the finer one-off check above to 2%.
- **Pla 2018** (18 min, 458k tetrahedra at order 3, 6.39M unknowns): every point within tolerance; under the wire's
  centre at 0.6 µm deep ε_⊥ −0.533 against −0.52 and ε_zz 0.168 against 0.17; the scale ours/theirs 1.077 (smoke
  1.075): converged.
