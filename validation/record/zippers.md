# Zippers

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Chan 2009 zipper

Paper: [Chan 2009](https://doi.org/10.1364/OE.17.003802).

**Result: g_OM pass; frequencies not reproduced.** g_OM of h1d, h3d and h9d is +5.9%, −4.9% and −8.7% from Table 1
at medium with the light up to the pads, the common modes 0. The MHz modes are 8 to 40% high, and the paper's
compression mode is below what its stated Y, ρ and l allow: the difference is in the paper's model. Its twisting and
compression modes together point to rails thinner than stated (75 to 100 nm for 150), as do its mass and the
compression pair's splitting. But no single dimension fits all of Table 1 within 5%, even with the stress and Y
fitted: rails of 75 nm bring the flexural modes within 3% and leave h9 −8%, t1 +8% and c1 +13%. Neither the stress
nor the length can close it, as neither moves t1/c1. The paper's Eq. 2 fits its h modes with 1 GPa as the stress in
the beam, so its 1 GPa is most likely after release. The same model's [Eichenfield 2009](https://doi.org/10.1038/nature08061) zipper is within 3.1%.

### Chan 2009 zipper: the MHz modes under 1 GPa

**17 November 2026.** Office desktop, 4 threads. `prestress/run_chan2009_zipper.py` (fifteen
minutes), output `chan2009_zipper_desktop_20261117_0925.txt`; the same on a workstation on 20 and 30 November. The zipper of
Chan et al., [Opt. Express 17, 3802 (2009)](https://doi.org/10.1364/OE.17.003802): two silicon nitride beams 700 nm
wide and 400 nm thick, 100 nm apart, 55 holes each (267 × 400 nm), period 600 nm, l = 36 µm; ρ = 3100 kg/m³, Y =
290 GPa, "internal tensile stress σ ∼ 1 GPa". Table 1 lists 18 simulated frequencies: out of plane (v), in plane (h),
twisting (t) and compression (c), each common (c) and differential (d).

What the paper leaves open, chosen here: rectangular holes (Fig. 1b; the paper's filling fraction of 25.4%); the
clamping pads of Fig. 9 as one rectangle 3 µm wide and 2 µm long across both beams, clamped on the far face; l = 36
µm between the pads; ν = 0.23; the stress as a film stress of 1 GPa, released (`mechanics.release`). One octant, the
nitride only, order 2, 0.12 µm elements (47,348 unknowns). The release leaves a mean σ_xx of 455 MPa (971 MPa in the
rails beside a hole, −40 MPa in the webs).

| mode | Table 1 (MHz) | released from 1 GPa | difference | D_Q | without stress | difference |
| --- | --- | --- | --- | --- | --- | --- |
| v1c, v1d | 5.95, 6.15 | 6.555, 6.922 | +10.2%, +12.6% | 4.98, 5.19 | 2.497, 2.652 | −58.0%, −56.9% |
| v2c, v2d | 12.30, 12.70 | 13.564, 14.417 | +10.3%, +13.5% | 3.63, 3.64 | 6.685, 7.191 | −45.7%, −43.4% |
| v3c, v3d | 19.20, 20.00 | 21.573, 23.145 | +12.4%, +15.7% | 2.72, 2.67 | 12.779, 13.921 | −33.4%, −30.4% |
| h1d, h1c | 7.91, 7.94 | 8.572, 8.607 | +8.4%, +8.4% | 2.22, 2.21 | 5.669, 5.707 | −28.3%, −28.1% |
| h2d, h2c | 18.20, 18.30 | 19.746, 19.821 | +8.5%, +8.3% | 1.65, 1.64 | 15.313, 15.400 | −15.9%, −15.8% |
| h3d, h3c | 31.80, 32.00 | 34.874, 34.978 | +9.7%, +9.3% | 1.39, 1.38 | 29.607, 29.737 | −6.9%, −7.1% |
| h9d, h9c | 167.70, 168.00 | 195.422, 193.651 | +16.5%, +15.3% | 1.08, 1.08 | 187.813, 186.287 | +12.0%, +10.9% |
| t1d, t1c | 41.00, 41.10 | 49.971, 49.707 | +21.9%, +20.9% | 1.02, 1.03 | 49.443, 49.117 | +20.6%, +19.5% |
| c1c, c1d | 78.60, 79.40 | 109.163, 111.264 | +38.9%, +40.1% | 1.00, 1.00 | 108.969, 111.038 | +38.6%, +39.8% |

- **The stress is needed and has the right size**: without it the flexural modes are 7 to 58% low, released from
  1 GPa 8 to 16% high. The twisting and compression modes do not feel it (D_Q 1.00 to 1.03) and are 21% and 40% high,
  so the difference is in the stiffness, mass or length of the paper's model.
- **Table 1's compression mode is below what the stated parameters allow.** Holes soften a beam along x, but not
  below its two rails alone (0.429 of the section) carrying all its mass (0.746): c1 > √(Y/ρ) / 2l · √(0.429 /
  0.746) = 101.8 MHz, for Table 1's 78.6. That needs beams of 47 µm or longer, or Y below 173 GPa. Our side checked:
  the same beams solid give c1 = 134.41 MHz for √(Y/ρ) / 2l = 134.33, and h1 = 5.361 MHz for the clamped beam's
  5.370. The mass points the same way: our two beams are 47.9 pg, the paper's m_u = 43 pg is 33 µm of beam.
- **No choice of the model closes it** (mean over the 18 modes, then the largest difference): as above +15.6%,
  40.1%; order 3 or 0.08 µm elements +14.8 to +15.0%; ν = 0.27 +14.4%; pads 1 to 5 µm long or none +12.4 to +17.9%
  (longer pads split the common and differential pairs further: v1 0.20 MHz in the paper, 1.3 with 5 µm pads); Y =
  250 GPa (a common library value) +10.4%, 30.2%; half of 290 GPa −5.0%, 15.5% (the compression pair to 1.5%, the
  in-plane and twisting modes 5 to 15% low); 1 GPa not released +31% along x, +43% biaxial.

So this is not a check of the prestressed solve to better than about 10%; Unterreithmeier's strings are. The paper
does not say how the stress entered the model. Eichenfield 2009, from the same model at its stated 0.75 GPa, is within
3.1%, and Table 1's h1d is what this model gives released from 0.74 GPa [derived: f² is linear in the stress], but no
stress moves t1 and c1.

### Chan 2009 zipper: the cross-section and the labels

**26 November 2026.** Office desktop, 4 threads. `prestress/run_chan2009_cross_section.py`
(seven minutes), output `chan2009_cross_section_desktop_20261126_1446.txt`, with Y = 250 GPa `_1501`. The model
above, with one dimension of the beams changed at a time.

**The argument.** t1 / c1 depends only on ν and the cross-section: for a uniform beam √(G J / (E I_p)). Table 1 has
0.520, the stated beams 0.452; ν alone would need ν ≈ −0.07 [derived]. So no length and no isotropic material give
Table 1's t1 and c1 together. **The labels hold**: from 30 to 120 MHz only the t1 and c1 pairs split as Table 1's
do (0.26 and 2.10 MHz here, 0.1 and 0.8 there); the nearest others, v5 and h5, split by 3.9 and 0.02 MHz.

| beams | t1/c1 | mass (pg) | c1 split | v1c | h1d | h9d | t1d | c1c | mean | largest |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Table 1 | 0.520 | 43 | 0.80 | 5.95 | 7.91 | 167.70 | 41.00 | 78.60 | | |
| as stated: rails 150 nm | 0.452 | 47.9 | 2.10 | 6.55 | 8.57 | 195.42 | 49.97 | 109.16 | +15.6% | 40.1% |
| w 600 nm (rails 100) | 0.492 | 39.0 | 1.54 | 6.23 | 7.72 | 165.05 | 50.91 | 102.50 | +6.8% | 31.0% |
| holes 500 across (rails 100) | 0.472 | 44.3 | 1.31 | 5.90 | 7.92 | 173.31 | 46.20 | 97.03 | +4.9% | 23.9% |
| holes 550 across (rails 75) | 0.497 | 42.5 | 0.92 | 5.43 | 7.39 | 153.04 | 44.32 | 88.47 | −3.2% | 12.6% |
| the same, Y 250 GPa, from 1.4 GPa | 0.500 | 42.5 | 0.86 | 6.13 | 7.82 | 146.18 | 41.46 | 82.32 | −1.1% | 13.3% |

Also run, and further off: t 300 or 500 nm (+11.5%, +19.5%), rails 200 nm (+22%), holes 450 across (+11.0%), holes
350 along (+17.5%).

- **Thinner rails than stated, three ways.** With rails of 75 to 100 nm instead of 150 the mass comes to the paper's
  43 pg, the c1 pair splits as in Table 1, and t1/c1 rises towards 0.520; each is independent of the stress. A
  thicker slab or a narrower beam raises t1/c1 too, but not the mass and the split together.
- **With rails of 75 nm, Y = 250 GPa and 1.4 GPa**, t1, v1c and h1d are within 3%, but c1 stays 5% high and h3d and
  h9d go 6% and 13% low: thin rails soften the in-plane bending that the higher modes feel. So the paper's model most
  likely had holes wider across than 400 nm, and probably more than that one change; it does not give enough to pin
  it down.

**17 December 2026: one dimension at a time, the stress and Y fitted.** Office desktop, 4 threads,
`prestress/run_chan2009_cross_section.py --fitted` (12 minutes), output
`chan2009_cross_section_fitted_desktop_20261217_1022.txt`. Each cross-section was solved unstressed (f0) and
released from 1 GPa (f1). Then f² = s f0² + S (f1² − f0²) was fitted to all 18 modes of Table 1: S is the film stress
and s is Y over 290 GPa. f² is linear in the stress, and the released stress does not depend on Y.

| beams | t1/c1 | mass (pg) | Y 290: S (GPa) | rms | flexural | t1 | c1 | Y fitted (GPa), S | rms | flexural | t1 | c1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| as stated: rails 150 nm | 0.452 | 47.9 | 0.70 | 15.9% | −5 to +15% | +21% | +39% | 187, 0.91 | 6.0% | −7 to +5% | −2% | +12% |
| holes 500 across (rails 100) | 0.472 | 44.3 | 0.97 | 9.0% | −2 to +3% | +12% | +24% | 229, 1.11 | 4.9% | −7 to +4% | 0% | +10% |
| holes 550 across (rails 75) | 0.497 | 42.5 | 1.25 | 5.8% | −8 to +2% | +8% | +13% | 268, 1.31 | 5.3% | −11 to +3% | +4% | +8% |
| holes 600 across (rails 50) | 0.544 | 40.6 | 1.82 | 8.8% | −23 to +6% | +4% | −2% | 332, 1.71 | 8.0% | −19 to +4% | +11% | +5% |
| t 550 nm | 0.503 | 65.9 | 0.49 | 19.0% | −8 to +15% | +35% | +40% | 175, 0.80 | 8.3% | −11 to +11% | +5% | +9% |
| t 650 nm | 0.519 | 77.9 | 0.34 | 21.3% | −14 to +24% | +39% | +40% | 168, 0.73 | 10.5% | −14 to +16% | +7% | +6% |
| w 600 nm (rails 100) | 0.492 | 39.0 | 0.91 | 13.5% | −6 to +6% | +24% | +31% | 212, 1.07 | 9.2% | −15 to +7% | +6% | +12% |
| w 550 nm (rails 75) | 0.518 | 34.5 | 1.11 | 13.4% | −13 to +7% | +24% | +24% | 231, 1.22 | 11.6% | −20 to +9% | +11% | +10% |
| holes 200 along | 0.501 | 51.6 | 0.76 | 16.8% | −4 to +16% | +31% | +36% | 182, 0.98 | 5.9% | −9 to +6% | +4% | +8% |
| Table 1 | 0.520 | 43 | | | | | | | | | | |

- **No single dimension fits the three families together.** Rails of 75 nm with 1.25 GPa put 14 of the 18 modes
  within 3%, but leave h9 −8%, t1 +8% and c1 +13%. Rails of 50 nm bring t1 and c1 within 4%, but h9 drops 23%: the
  rails that set the compression mode also carry the in-plane bending. A slab of 650 nm or beams of 550 nm reach
  Table 1's t1/c1, but then the mass is wrong (78 or 35 pg) and the flexural modes are 14 to 20% off.
- **Stress and length are out**: the stress does not move t1 and c1 (D_Q 1.00 to 1.03), and the length scales both
  alike, so neither changes t1/c1.
- **The 1 GPa is most likely the beam's stress after release.** The paper's Eq. 2 (p. 3812), with σ = 1 GPa as the
  axial stress of a beam of width (1 − f) w, gives h1, h2, h3 and h9 within +2, −5, −10 and −5% of Table 1. With
  σ (1 − ν) = 0.77 GPa, a film's biaxial 1 GPa released in a narrow beam, it gives −10 to −18%. The paper says this
  equation "fits the numerical data reasonably accurately", so its FEM had about 1 GPa in the beams. That matches
  the 1.25 GPa of film the rails of 75 nm want. The paper itself lists σ with the properties of the film
  ([22, 23], Verbridge [2006](https://doi.org/10.1063/1.2204829) and [2008](https://doi.org/10.1063/1.2822406)), without saying which.

### Chan 2009 zipper: g_OM

**17 November 2026.** Office desktop, 4 threads. `prestress/run_chan2009_coupling.py` (four
minutes), output `chan2009_coupling_desktop_20261117_1316.txt`; the gap and static checks `_gap3_..._1302` and
`chan2009_static_desktop_20261117_1311.txt`; all three the same on a workstation on 20 and 30 November. Table 1 gives g_OM
in units of ω_c/λ_c: h1d 1.24, h3d 1.16, h9d 0.63, the common modes ≈ 0, for a mode normalized to an rms of 1 over
the beam (Eq. 3), per half the change in gap, from the moving boundary only (BENCHMARK_DATA.md). Here g_OM = |g_MB| /
(x_zpf · rms), x_zpf = √(ħ / 2MΩ) with M = ∫ρ|u|² as solved (46.1 to 48.1 pg), rms over l of u_y mid-rail.

**The model**: the zipper above with air and an optical PML around its centre, the nitride beyond carrying the
mechanics only; n = 2, p = 0. **20 November 2026**, the workstation, 32 threads:
smoke and medium with the light over 10 holes and up to the pads (27).

| | smoke, 10 holes | smoke, 27 | medium, 10 | medium, 27 | Table 1 |
| --- | --- | --- | --- | --- | --- |
| elements; across the gap | 50,727; 1.6 | 123,321; 1.6 | 173,124; 3.1 | 413,477; 2.8 | |
| optical unknowns; Q | 439,515; 1.2×10³ | 1,126,710; 2.6×10⁶ | 1,527,729; 1.2×10³ | 3,795,702; 3.5×10⁶ | |
| g_OM h1d (ω_c/λ_c) | 1.314 | 1.313 | 1.314 | 1.313 | 1.24 (+5.9%) |
| h3d | 1.114 | 1.103 | 1.114 | 1.103 | 1.16 (−4.9%) |
| h9d | 0.582 | 0.575 | 0.581 | 0.575 | 0.63 (−8.7%) |
| static L_OM (µm) | 1.779 | 1.778 | 1.780 | 1.778 | |
| h1d f (MHz) | 8.575 | 8.560 | 8.558 | 8.549 | 7.91 |

- **g_OM agrees within 9%, where the frequencies are 8 to 16% off**: the coupling depends on the mode shapes and the
  light, not on the stiffness the frequencies miss, and the paper's g_OM is an estimate (the mode averaged over the
  light's intensity). The order is the paper's; h9d / h1d is 0.44, the paper 0.51 ("approximately half"). h5d and
  h7d, not in Table 1, have 0.953 and 0.761.
- **Converged**: medium moves g_OM by under 0.2% from smoke, 2.8 elements across the gap instead of 1.6 by under
  0.1%, and the surface form is within 1.6% of the volume form. The light up to the pads lowers h3d and h9d by 1.0%
  and 1.2%, likely through the tail of the optical mode the PML 10 holes out takes (Q 1.2×10³ against 3.5×10⁶).
- **The optical mode and the static tuning**: the bonded fundamental at 195.267 THz, a_m/λ_c = 0.3908 for the
  paper's 0.3927. Moving both beams apart, L_OM = 1.779 µm = 2.97 a_m = 1.16 λ_c at s = 100 nm; at s = 60 nm 1.90 a_m
  = 0.733 λ_c, where the text gives "L_OM / a_m ≈ 2" and "L_OM ≈ 0.8 λ_c". h1d's modal 1.314 is 1.52 times the static
  λ_c / L_OM.

## Eichenfield 2009 zipper

**Result: pass.** Released from the stated 0.75 GPa, h1c and h1d are 3.1% below the paper's FEM and split as in the
paper; the static L_OM is 6.6% below its FEM and λ_c 1.3% above the measured. h1d's L_OM is 18% below the measured
one, which lies between the static and the modal coupling. Medium is within 0.2% of smoke.

**17 November 2026.** Office desktop, 4 threads with the scripts of the section above.
`prestress/run_eichenfield2009_zipper.py` (five minutes), output `eichenfield2009_desktop_20261117_1305.txt` (on a workstation
on 20 November, and on 30 November: the same).
Eichenfield et al., [Nature 459, 550 (2009)](https://doi.org/10.1038/nature08061): the device of its SEM (SI), two beams
36 µm long, 650 nm wide, 400 nm thick, 120 nm apart, 55 holes of 330 × 330 nm, a = 640 nm. Its FEM frequencies, h1c 8.19
and h1d 8.16 MHz, are "when accounting for ∼0.75 GPa of internal tensile stress"; its FEM is Chan 2009's ("comparison to
FEM mechanical simulations [Chan et al. 2008]"). So what it does not give is taken from Chan 2009
(`zippers.EICHENFIELD2009`): Y = 290 GPa, ρ = 3100 kg/m³, ν = 0.23, the pads, the grade over the central 15 holes,
rectangular holes. The two beams are 43.2 pg, the paper's m_x 43 pg.

The MHz modes on the nitride alone (elements of 0.12 µm, order 2), in MHz:

| | h1c | h1d | h2d | h3d | v1c | t1d | c1c | h9d | h1 against the paper |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| paper (FEM) | 8.19 | 8.16 | | | | | | | |
| released from 0.75 GPa | 7.938 | 7.910 | 18.367 | 32.662 | 6.072 | 49.191 | 112.374 | 185.983 | −3.1% |
| released from 1 GPa | 8.604 | 8.577 | 19.475 | 34.046 | 6.811 | 49.322 | 112.420 | 188.143 | +5.1% |
| 0.75 GPa along x, not released | 9.143 | 9.117 | 20.282 | 35.055 | 7.486 | 49.287 | 112.409 | 188.581 | +11.6% |
| without stress | 5.386 | 5.355 | 14.496 | 28.085 | 2.526 | 48.797 | 112.239 | 179.340 | −34% |

The coupling, on the model with light (smoke, the light over 10 holes, 56,441 elements, 1.9 across the gap; the
webs below target too):

| | phofo_sim | paper |
| --- | --- | --- |
| λ_c of the bonded mode | 1563.3 nm | measured 1543 nm (+1.3%) |
| static L_OM at s = 120 nm | 1.963 µm | FEM 2.1 µm (SI 2.09): −6.5% |
| h1d, 7.913 MHz: L_OM | 1.294 µm (g_OM/2π = 148 GHz/nm) | measured 1.58 µm (123 GHz/nm): −18% |

- **At the stress the paper states, h1 is 3.1% low**, and the pair is split as in the paper: h1c above h1d by 0.028
  MHz (paper 0.03). The paper's h1 is what this model gives released from 0.84 GPa [derived: f² is linear in the
  stress, to 0.2% in f over these runs]; Chan 2009's h1d is what its model gives from 0.74 GPa, for its stated 1
  GPa.
- **A stress that is not released is further off** (+11.6%), as for Chan 2009.
- **The static L_OM is 6.5% below the paper's FEM**, as Chan 2009's at s / a_m = 0.1 (1.90 a_m for ≈ 2): our
  coupling a few percent stronger than theirs, in both papers.
- **The measured coupling of h1d is 18% weaker than ours** (L_OM 1.58 against 1.29 µm). The paper set its
  measurement beside the static FEM, 2.1 µm; the h1d mode in the paper's normalization couples 1.52 times more
  strongly than the static tuning, so the measurement lies between the two. The wavelength (+1.3%) depends on the
  grade of the lattice, which is not published.

**20 November 2026: medium, the light up to the pads.** The workstation, 32 threads
(24 minutes). 453,359 elements, 3.5 across
the gap, all features on target; 4,168,446 optical unknowns, Q 3.4×10⁵. λ_c 1563.2 nm, static L_OM 1.962 µm (−6.6% of
the FEM's), h1d at 7.887 MHz with L_OM 1.296 µm (−18.0% of the measured): within 0.2% of smoke. h3d's g_OM is 0.993 for
1.006 at smoke (−1.3%), as h3d's in Chan 2009 with the light up to the pads.

## g0's mass with a solid in the optical PML

**Result: fixed.** g0's mass counted a solid inside the optical PML √5 times; found on a tethered zipper of the group,
fixed on 10 November 2026, and tested in `tests/test_optomechanics.py`.

**The bug.** NGSolve's `Integrate` over a region with a PML set weights the integrand by |det J| of the PML's
stretch: √5 = |1 + 2j| for the optical strength 2j. `optomechanics.g0` computed the mode's mass with the optical
PML still on, so the solid inside it (`si_pml`, the beam through the PML end) counted √5 times its mass, and g0
was low by √(true mass / counted mass).

- It matters only for a mechanical mode that moves in that solid: a tethered zipper's MHz bowing modes, whose
  g0 came out up to 4.5% low with the light ending 6 to 8 holes from the centre, less with more holes.
- Not the confined GHz modes (the zipper's and the [Chan 2012](https://doi.org/10.1063/1.4747726) cavity's breathing modes).
- g0 now integrates the mass without the PML (`Coupling.prepare_mechanical`), and the photoelastic overlap
  outside it, like the optical norm. `tests/test_optomechanics.py` checks it on a beam through the optical PML
  (1.196 times the real mass before the fix). Its first version passed without the fix: `pytest.approx(rel=...)`
  also has an absolute tolerance of 1e-12, which any two masses in kg are within; the test sets `abs=0`.

## Zipper of two Chan 2012 beams

**Result: no reference.** At a 100 nm gap the supermodes split by 1.48 THz, and g0 of the differential breathing
mode is 742.3 kHz, 1% above two uncoupled cavities (734 kHz).

**10 November 2026.** Office desktop, smoke. `nanobeam.zipper`: two published [Chan
2012](https://doi.org/10.1063/1.4747726) beams, a quarter of one beam with half the gap; the class of the plane y = 0 in
the gap picks the supermode. 31.6k elements and 350k optical unknowns per class at a 100 nm gap.

| gap | supermode (y = 0) | f_o (THz) | Q_o |
| --- | --- | --- | --- |
| 1.0 µm | pec (bonding) | 193.532 | 6.29e5 |
| | pmc (antibonding) | 193.534 | 6.32e5 |
| 100 nm | pec (bonding) | 192.401 | 3.43e5 |
| | pmc (antibonding) | 193.880 | 6.41e5 |

- **Wide gap:** both supermodes are the single cavity's mode (193.524 THz, Q 6.29e5), split by 2 GHz.
- **100 nm gap:** they split by 1.48 THz; the bonding mode moves down by 1.1 THz and loses half its Q.
- **Mechanics:** the breathing modes (5.1515, 5.354, 5.576 GHz) are degenerate between differential and common:
  air does not couple the beams.
- **g0, differential breathing mode with the bonding optical mode:** 742.3 kHz (MB 78.8, PE 663.5, MB surface
  form 78.5), m_eff 272.9 fg (both beams). Two uncoupled copies of the single cavity give 1038/√2 = 734 kHz; the
  gap adds 1% through the moving boundary. With the antibonding mode: 739.0 kHz. The common modes have g0 = 0.
