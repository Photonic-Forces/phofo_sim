# Nanoparticles heated by light

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

Light to heat to temperature on particles and disks that papers publish models of: each benchmark checks our routes
against an exact answer or against each other (pass/fail), and compares with the paper's model as context. Run with
`heat_in_time/run_heat_in_time.py`; the reference values and where they come from are in [BENCHMARK_DATA.md, Part
5](../../phofo_sim/benchmarks/BENCHMARK_DATA.md#part-5-photothermal-forces-heat-and-thermo-optics).

**24 December 2026, the materials as solids, one density each.** Office desktop, 4 threads, smoke, before and after:
setoura2013, zograf2017, rouxel2020, park2012, duh2020, duh2020_steady, ekici2008, panais2023, panais2024, fiedler2025,
kanellopulos2025, mie_absorption and baffou2011. All pass both times, and no compared value moves by more than 1.1e-5
(the rod on quartz at 1.5 ns: quartz 2648 for 2649 kg/m³). Each names the faces it holds at the bath (`fixed=`), so none
needs `mechanics=None`. The full level was not repeated.

## A particle in a plane wave

**Result: pass against Mie; explained against Barella et al. ([ACS Nano 15, 2458
(2021)](https://doi.org/10.1021/acsnano.0c06185)).** Silicon and gold spheres follow the Mie series to 2.2e-3 at smoke
and 1.0e-4 at full, also over a layered background. Barella's σ_abs of an 80 nm gold sphere at 532 nm: ours 5-7% above
their FEM on glass, 9-12% below on sapphire; lit through the substrate and normalised in the water, sapphire over glass
is 1.108 against their 1.118, within 1% (their two values are printed to three digits). Each σ_abs is then 0.83-0.84
of theirs, which their unstated gold and normalization leave a difference with the paper.

**What is modelled.** `driven.plane_wave` lights a particle in a homogeneous medium, or at normal incidence on a
substrate (the Fresnel field of the bare interface), in the scattered-field form: the current -iωε₀ (ε - ε_b) E_b in the
particle, solved by `driven.solve`. `driven.cross_sections` gives σ_abs from ½ ω ε₀ ∫ Im ε |E|² and σ_ext from the
incident wave's work on the particle (no far field); `driven.heat_source` hands the absorbed density to `thermal`. A
quarter, order 3 (4 at full), the mesh curved at the solve's order, elements 0.3 R in the sphere and R in the medium;
the medium to λ/4 beyond the sphere and a radial PML 3λ/4 thick, λ the longest wavelength in the medium. Against Mie:
silicon, R = 0.1 µm, ε = 15.072 + 0.152i, in vacuum, x = 0.70-1.40 (MD 0.78, ED and MQ 1.05-1.15, EQ 1.4); gold, R = 50
nm, ε = -11.573 + 1.259i, in water, x = 0.5-1.0; the gold sphere 10 nm above a substrate of water, lit from above and
below. Barella: an 80 nm gold sphere in water (n 1.3354, Daimon & Masumura, [Appl. Opt. 46, 3811
(2007)](https://doi.org/10.1364/AO.46.003811)) on fused silica (1.4607; Malitson, [JOSA 55, 1205
(1965)](https://doi.org/10.1364/JOSA.55.001205)) or sapphire (1.7717, ordinary; Malitson & Dodge, JOSA 62, 1405 (1972)),
Johnson & Christy's gold ([PRB 6, 4370 (1972)](https://doi.org/10.1103/PhysRevB.6.4370)) at 532 nm (-4.681 + 2.427i),
sunk 1 nm.

| Q_abs, Q_ext against Mie | smoke | full |
| --- | --- | --- |
| silicon, x = 0.70-1.40 | 2.2e-3 (x = 1.40); the others 2e-7 to 7e-4 | 1.0e-4 (x = 0.78; x = 1.40: 2.9e-5) |
| gold, x = 0.5-1.0 | among the others | 6.3e-5 (x = 0.5) |
| the gold sphere over a substrate of water, from above and below | 3e-5 to 9e-5 | 9.0e-5 |

| Barella: σ_abs (10³ nm²) | ours from above, from below (smoke; full within 1%) | their FEM |
| --- | --- | --- |
| on glass; on sapphire | 17.69, 18.03; 16.64, 17.18 | 16.9; 18.9 |
| sapphire over glass | 0.94-0.95 | 1.12 |
| their ESI's inputs, 2 nm embedded, from the water: glass, sapphire | 17.40, 16.48 (0.947) | |
| the same through the substrate; with I taken in the water | 17.85, 16.99; 20.32, 22.52 (1.108) | 1.118 |

- **Full, 14 December 2026.** A workstation, 16 threads, the code after the 13 December review.
  `heat_in_time/run_heat_in_time.py --levels full --cases slab radiating mie substrate baffou zograf membranes rods
  blocks` (2.3 hours, nine cases).
  Gold and Barella from 12 December.
- **Smoke, 13 December 2026.** Office desktop, 4 threads, after the review, each case in its own process
  ([Code reviews](solvers-forms-and-code-review.md#code-reviews)); `benchmarks.mie_absorption.run` and `run_substrate`, `pytest -m slow`.

Findings:

- **The PML in wavelengths.** One 4 R thick (a third of a wavelength for gold at x = 0.5) left Q_ext 2.7% off; sized
  by the wavelength the largest error is the mesh's, at silicon's quadrupoles (4 elements per wavelength in the sphere).
- **A metal's mesh size**: where Re ε ≤ 0 the wavelength in a material is λ/√|ε| (the skin depth times 2π), not
  λ/√(Re ε), NaN in gold (`materials.waves.optical_wavelength`).
- **Barella's ratio.** Theirs rises by 12% from glass to sapphire, ours falls by 5%: sapphire reflects more
  (r = -0.14 from the water) and shifts the plasmon away from 532 nm, both lowering σ_abs per unit intensity.
- **Barella's inputs, read, 14 December 2026** (the ratio explained). Their ESI (§2.2, p. 8): CST 2019, the sphere 2 nm embedded or
  apart (within 3%, Fig. S6); "s-polarized", no side or angle; gold "fitted from" Johnson & Christy; glass 1.52,
  sapphire 1.77; the irradiance's normalisation not stated. Their inputs alone keep sapphire below glass (0.947). Lit
  through the substrate with I in the water (σ times n_s/n_w), 1.108 against their 1.118, a factor 0.832 and 0.839 left
  on the two: their FEM's gold is broader than Johnson & Christy (their Fig. S6: 12.7 against our 11.14 at 462 nm; their
  Mie inset matches ours to 1-2%). Not proven, since the ESI states neither. The experiment is lit from the water, as
  ours.
- **Not their gold either, 15 December 2026** (smoke, office desktop, 4 threads, 4 minutes; a script not kept in the
  repo; their Fig. S6 digitized). Over 452-602 nm on glass their σ_abs over ours falls from 1.14 to 0.87 lit from the
  water and from 0.999 to 0.725 lit through the substrate with I in the water: no illumination makes theirs a multiple
  of ours, their plasmon is weaker against the interband. A gold fitted to S6 at 532 nm (ε -5.985 + 3.959i) lowers ours
  by 0.867 on glass but 0.913 on sapphire, so sapphire over glass becomes 1.167, further from their 1.118 than Johnson &
  Christy's 1.108. Their ratio at 452 nm also grows with the size (0.837, 0.999, 1.012 at 48, 80, 103 nm; at 532 nm
  0.686, 0.834, 0.904), which no one gold does. So neither their illumination nor their gold alone explains S6: a
  difference with the paper ("Known differences"), not with this code.

## A gold sphere on a substrate under CW light

**Result: pass against the exact answer; context against the paper.** An isothermal sphere half-embedded at an interface
is Eq. 1 with the mean k: ours to 6.4e-5 at smoke and 6.1e-6 at full. Setoura's Table 1 simulated column is the sphere
0.3 nm above the substrate in a planar 2-D cut, not our sunk 3-D sphere (14 December).

**What is modelled.** A gold sphere 100 nm across on borosilicate glass, CaF₂ or sapphire in air, glycerol or water,
heated evenly, steady (`benchmarks.setoura2013`), with Setoura et al., [ACS Nano 7, 7874
(2013)](https://doi.org/10.1021/nn402863s), SI Table S1's k (air 0.024, glycerol 0.28, water 0.6, glass 1.0, CaF₂ 9.72,
sapphire 42.0, Au 314 W/(m K)). A quarter inside half-spheres of 1 µm of medium and substrate, h = k/r on each half of
the outer face (exact for C/r). Smoke: order 3, the sphere's elements 0.3 a, the contact's r_c/2, 1,295 elements; full:
order 4, 0.15 a, r_c/4, 3,959 elements. The exact check uses k_Au 10⁴ times theirs; sunk 0.3 nm is their Scheme 2b (a
contact 11 nm across), their gold.

| half-embedded, isothermal: rise per watt | ours (smoke) | exact | smoke | full |
| --- | --- | --- | --- | --- |
| water on glass | 1,989,310 K/W | 1,989,437 | 6.4e-5 | 4.3e-7 |
| glycerol on CaF₂ | 318,293 | 318,310 | 5.4e-5 | 9.1e-7 |
| air on sapphire | 75,741 | 75,745 | 4.8e-5 | 6.1e-6 |

| sunk 0.3 nm: k_eff = 1/(4π a R) in W/(m K); ours; their measured, simulated, Eq. 2 | glass | CaF₂ | sapphire |
| --- | --- | --- | --- |
| air | 0.091; 0.2, 0.23, 0.51 | 0.40; 0.6, 0.54, 4.87 | 1.39; 1.1, 0.60, 21.0 |
| water | 0.69; 0.8, 0.80, 0.8 | 1.52; 2.7, 3.25, 5.16 | 2.77; 3.9, 5.43, 21.3 |
| glycerol | 0.41; 0.6, 0.55, 0.64 | 0.97; 2.5, 2.44, 5.0 | 2.04; 3.7, 3.85, 21.1 |

Ours moves by 0.3% at most from smoke to full.

**12 December 2026, full.** A workstation, 8 threads.
`heat_in_time/run_heat_in_time.py --levels full --cases nitride setoura --threads 8` (41 s).
**12 December 2026, smoke.** Office desktop, 4 threads. `heat_in_time/run_heat_in_time.py --levels
smoke --cases setoura`, output `heat_in_time_levels-smoke_cases-setoura_desktop_20261212_1313.txt` (6 s).

- **Exact only for an isothermal sphere**: C/r outside carries k_med C/a² through the top half and k_sub C/a² through
  the bottom, which an evenly heated sphere delivers only if the gold carries the difference. With their k_Au = 314
  the mean is above Eq. 1 (plus the sphere's own a²/(15 k_Au V)) by 6e-5 on glass in water, 1.1% on CaF₂ in glycerol
  and 5.1% on sapphire in air, at smoke and full; the error goes as (k_sub - k_med)/k_Au. Their Eq. 1's
  "T(a) = T(r < a) = T_p" is off by up to 5% on sapphire.
- **Sunk, far from the mean of the two k**: the heat must cross the medium first. Their Eq. 2 column has 20.0-20.3
  for sapphire, the mean with k = 40, not Table S1's 42.
- **Their Fig. S13-1**, half-embedded in sapphire at 28.2 mW/µm² with their C_abs (Table S4): T_p 361, 350 and 353 K
  in air, glycerol and water, where the exact Eq. 1 gives 330, 324 and 325 K. Yet their Fig. S13-2 has k_eff close to
  the mean.
- **Table 1's simulated column is the separated model, 14 December 2026**: the sphere 0.3 nm above the substrate (Scheme
  2c). Their Fig. 6c gives 587 K at 6.3 mW/µm² in air on sapphire separated (333 K at a point contact, 324 K sunk),
  k_eff = 0.60, Table 1's value; their text uses it for Fig. 5 too (p. 7880). In their 2-D (x-z) a contact spreads
  logarithmically: their sunk 5.6 W/(m K) against our 3-D 1.39. So the measured k_eff stays the comparison; ours is
  below it in 8 of 9 pairs, and contact alone does not reach it (each pair would need its own sinking, 1-10 nm, against
  an AFM roughness of 1 nm).
- **Not done**: a 3-D separated sphere; the point contact (Scheme 2a); the optics (C_abs on the substrate); Russo 2026
  (Russo et al., [arXiv:2605.00587 (2026)](https://arxiv.org/abs/2605.00587); its SI).

## A gold sphere in water: the chain

**Result: pass against exact answers; explained against the papers but the low-G rows of Fig. 7e (not reproduced).** Light to
temperature on a gold sphere in water, as Baffou & Rigneault ([PRB 84, 035415
(2011)](https://doi.org/10.1103/PhysRevB.84.035415)): σ_abs, the steady rise, the cooling after a pulse and Γ follow Mie
and the exact solutions to 1.3e-3 at smoke and 6.3e-5 at full. Their Fig. 6 within 3%; Fig. 2 follows σ_ext; Fig. 7e's
high-G rows are their coarse grid's error. Hu & Hartland's τ ([J. Phys. Chem. B 106, 7029
(2002)](https://doi.org/10.1021/jp020581+)) within 2% fitted their way; Ekici's rod (Ekici et al., [J. Phys. D 41,
185501 (2008)](https://doi.org/10.1088/0022-3727/41/18/185501)) 13.7% from its sphere on absolute K, as their 13.5%.

**What is modelled.** A gold sphere of R = 50 nm in water under a plane wave at 520 nm (`benchmarks.baffou2011`):
Johnson & Christy's gold ([PRB 6, 4370 (1972)](https://doi.org/10.1103/PhysRevB.6.4370)), Daimon & Masumura's water
([Appl. Opt. 46, 3811 (2007)](https://doi.org/10.1364/AO.46.003811); 1.3354), their Table I constants
(`thermal="baffou2011"`). One mesh for optics and heat, as for the particle in a plane wave, the PML given the water's
heat, h = k_w/r outside; order 3 at smoke, 4 at full. The pulse heats the lattice as E₀ e^{-t/τ_e}/(Vτ_e), τ_e = 1.7 ps.
Γ, the peak of one pulse in the water over the CW rise (their Eq. 48), at R = 5 nm for G = ∞, 500 and 100 MW/(m² K),
read at 1.001 R in the water. Hu & Hartland (`thermal="hu2002"`): a sphere from a uniform start, G → ∞, read at 2R/3.
Ekici's rod, 48 nm long, 14 nm across, in water (`thermal="ekici2008"`), G = 105 MW/(m² K), against the sphere of its
volume (`benchmarks.ekici2008`).

| what (unknowns smoke; full) | smoke | full |
| --- | --- | --- |
| σ_abs, σ_ext against Mie (71,848; 669,180) | 4.1e-5, 7.7e-6 (7.1e-5, 4.8e-5 since 13 December) | 6.3e-5, 5.0e-5 |
| steady, T over the water shell against the monopole (15,698; 153,111) | 6.4e-6 | 3.5e-10 |
| the particle's mean 0.3, 1, 3 ns after the pulse | 1.2e-4, 1.8e-6, 1.3e-5 (3e-5 to 6e-5 since 13 December) | 3e-8 to 2.8e-7 |
| Γ at R = 5 nm, G = ∞, 500, 100 MW/(m² K) (7,697; 40,290) | 7e-5, 1.3e-3, 2.8e-4 | 5.3e-6, 3.0e-6, 3.2e-7 |
| Ekici: the equal sphere against the exact solution; the rod, reduced model against Laplace (7,904; 46,286) | 1.3e-4; 1.7e-6 | 1.9e-7; 2.0e-8 |
| Fig. 6: the exact centre's peak / T₀ and when, 2R = 100 nm; 10 nm | 0.914 at 6.69 ps for 0.92 at 6.8 ps (0.6%, 1.6%); 0.494 at 3.28 ps for 0.48 at 3.2 ps (2.8%, 2.5%) | — |
| Fig. 7e: paper/exact - 1 of Γ | -36% to +18% | -36.1% to +18.4% |
| Hu & Hartland, τ (ps), β at D = 15, 26, 40, 50 nm fitted their way; Table 1: 17, 55, 129, 199; 0.35, 0.40, 0.43, 0.44 | 16.9, 54.6, 129.2, 199.1; 0.353, 0.397, 0.424, 0.436 | 17.0, 54.7, 129.2, 199.1; 0.354, 0.397, 0.424, 0.436 |
| Ekici: rod over sphere - 1 on absolute K at 192, 250, 600 ps (620 at full); their 13.5% near 250 ps, 8% at 620 | 13.7%, 13.3%, 6.9% | 13.7%, 13.3%, 6.5% |

Full tolerances (references.toml, 14 December): σ 3e-4, steady 1e-7, the pulse 3e-6, Γ 3e-5; Ekici's 3e-5.

- **Full, 14 December 2026.** A workstation, 8 threads (1,696 s
  `baffou2011`, 205 s `ekici2008`); σ, steady and the pulse from the 16-thread run in
  [A particle in a plane wave](#a-particle-in-a-plane-wave).
- **Smoke, 13 December 2026.** Office desktop, 4 threads, after the review ([Code reviews](solvers-forms-and-code-review.md#code-reviews));
  `baffou2011.run("smoke")`, `ekici2008.run("smoke")`, `pytest -m slow`.

Findings, 14 December 2026:

- **Fig. 2 follows σ_ext.** σ_abs = 19,959 nm² gives T_cw 5.29 °C, σ_ext = 34,404 nm² 9.13 °C and T₀ 30.66 °C at full,
  against their 9.2 and 31.0. No wavelength gives σ_abs that large; their gold's ε is not sourced and their Eq. 25 as
  printed is the scattering sum, so this is "consistent with", not shown.
- **Fig. 7e against the exact Γ** (not reproduced at G ≤ 300). Their printed table: from -36% (G = 50, R = 15 nm) to +18% (G = 1000, R = 50
  nm); above G = 300 the paper is 2-18% higher, below it 1-36% lower. The G = ∞ row is +8 to +12% at every R, above
  their own Fig. 6, which we match within 3%. Neither an instant start (Γ 317 at R = 5 nm, G = ∞) nor their lumped
  particle brings it closer.
- **Their scheme, reproduced, 15 December 2026** (explained above G = 300, not reproduced below). Appendix A's model 2 in
  numpy: a regular grid in ρ = r/R, RK4 in time, forward differences, the two interface nodes without heat capacity
  and set from Eq. A11 with the last step's neighbours. Fig. 7's grid is not stated (Fig. 3's: δρ = 0.015). On 13
  cells across the particle (δρ ≈ 0.077) it gives the rows G ≥ 400 within 2.9% rms (worst 8.9%): the +8 to +12% at
  G = ∞ is the scheme's first-order error at the interface, about +1.5 δρ at every G (+12% on 10 cells, +1.5% on
  100). It does not give the rows G ≤ 300 (still -20% to -42%), whose shortfall depends on R at fixed λK, which their
  dimensionless model cannot do; the cause is not stated in the paper. The 300 row's first four entries (75, 26, 13,
  8.5) are the 250 row's (76, 26, 13, 8.5) within 2%: most likely a copying slip. An independent Laplace solution
  (numpy, no phofo_sim) gives our exact Γ to the digits shown; Fig. 7e is one pulse (the 86 MHz train would add 21%
  to 59% at R = 50 nm).
- **Three readings of the low-G rows ruled out, 17 December 2026** (the exact solution, `spheres.sphere_temperature`,
  numpy; no FEM).
  - Not their T_cw. The particle's own CW rise, T_cw (1 + K), as the denominator overshoots the small radii (G 50,
    R 5 nm: +154%).
  - Not the particle's own peak. The particle's peak over its CW rise is 21-78% above the table.
  - Not a run stopped before the water peaks. The exact curve meets the table's values on its rise at 0.005 to
    0.057 R²/a_w (10 to 88 ps), neither one dimensionless nor one physical time.
  These rows stay a difference with the paper ("Known differences").
- **Hu & Hartland's fit.** With G → ∞ the curve is a function of t/D², so a fit to all of it has one β at every size
  (0.456 down to 5%); theirs grows with D. Their Fig. 1 (digitized) is our exact cooling at 2R/3 to 0.3 K from 100 to
  490 ps; their stretched exponentials sit 1.2-1.6 K above their own curves, and a free amplitude, a free baseline, log
  fits or other windows leave τ 9-35% short. Normalised from a reference 2.3 K below the ambient and fitted over 0-0.49
  ns, ours gives Table 1 within 2%: most likely a 298 K room against 300 K (`hu_hartland_fit`).
- **Ekici's rod against its sphere** (explained): on the rise within 1.7% heating (Ekici's 5%), 31% at most cooling
  (full: 31.3%, -25.7% at 1 ns); the rod's surface is 1.32 times the sphere's and through G sets the pace (τ_G: 72
  against 95 ps). In `ekici2008.run` as a note.
- **Ekici's error is on absolute K, 14 December 2026.** Their Fig. 10a is in K from 300 K and its error curve has its
  shape only on absolute K (table): our 31% is on the rise, their 15% on absolute K; their own curves at 600 ps differ
  by 25-33% on the rise, as ours.
- **Baffou's even source** is fine here (-1.6e-4 at 0.3 ns against the optical one), not before about 20 ps (R²/κ_Au).

## A silicon sphere on glass: on and off resonance

**Result: pass against exact answers; open against the paper.** Over air the chain is Mie's and the monopole's to 1.6e-3
at smoke and 1.8e-4 at full. On glass the two resonances heat most where Fig. 6b's curve peaks (within 0.1 nm), but 14%
and 8% less (128.7 and 499.5 K against 150 and 543 at 2 mW/µm², full); gold's most is 4.9% low. A 20% lossier silicon
fits the peaks but not the curve between them.

**What is modelled.** A crystalline silicon sphere on glass in air, a plane wave of 632.8 nm from above
(`benchmarks.zograf2017`), Zograf et al.'s model ([Nano Lett. 17, 2945
(2017)](https://doi.org/10.1021/acs.nanolett.7b00183), Methods: ε_Si 15.072 + 0.152i, ε_Au -11.573 + 1.259i, glass
2.123; k of air 0.022, glass 0.8; 20 nm cut off the bottom of every sphere; h = k/r on the outer face of each
hemisphere, ours as one CoefficientFunction about the centre). One mesh for optics and heat; elements 0.3 R, order 3 at
smoke, order 4 (146,955 over air) at full. The peaks are a bounded search over D (6 solves, to 0.2 nm; the quadrupole
over 220-240 nm).

| what | smoke | full | Fig. 6b, their curve |
| --- | --- | --- | --- |
| σ_abs, σ_ext over air at D = 230 nm, against Mie | 1.6e-3, 1.2e-3 | 1.6e-4, 3.7e-5 (12 December); σ_abs at 229.6 nm 1.8e-4 | |
| steady, T over the air against the monopole | 7.0e-7 | 3.0e-9 (2.1e-9 on the morning's code, whose reference was 0.1% higher; tolerance 1e-7) | |
| the magnetic dipole: the largest rise, where | 127.6 K at 159.5 nm | 128.7 K at 159.6 nm | 150 K at 159.5 nm |
| the magnetic quadrupole | 494.4 K at 229.6 nm | 499.5 K at 229.7 nm | 543 K at 229.6 nm |
| the same with Im ε_Si × 1.2 | 147.6, 537.3 K | | within 2% |
| MQ over MD; MQ over gold's most | 3.87 | 3.89 (over gold) | 3.62; "about 4" |
| gold, 100-350 nm | within 1% at 150 nm, 6-11% low from 200 nm | most at 350 nm, 128.4 K | 135 K (-4.9%) |
| switched on at the MQ: the centre at 50%, 63%, 90%, 99% | 36.7, 57.3, 237, 1,210 ns | 37, 57.6, 235, 1,210 ns | |

- **Full, 14 December 2026.** A workstation, 8 threads, the run in
  [A gold sphere in water: the chain](#a-gold-sphere-in-water-the-chain) (2,860 s);
  the quadrupole over 220-240 nm from the 16-thread run in [A particle in a plane wave](#a-particle-in-a-plane-wave);
  σ_ext and the times from 12 December.
- **Smoke, 13 December 2026.** Office desktop, 4 threads, after the review ([Code reviews](solvers-forms-and-code-review.md#code-reviews));
  `zograf2017.run("smoke")` (`pytest -m slow`).

Findings, 14 December 2026:

- **Fig. 6b: the curve, not the circles** (open). The text's "about 100 K" and "about 600 K" (p. 2949) are the measured
  circles; their model's curve, read at 600 dpi, is in the table (`FIG6B`, `FIG6B_GOLD`). Ours is low the same way on
  both peaks; with Im ε 1.2 times theirs (Aspnes & Studna, [PRB 27, 985
  (1983)](https://doi.org/10.1103/PhysRevB.27.985)) both within 2%, as Mie predicted.
- **Their silicon's loss, checked, 15 December 2026** (open). Their ε is Aspnes & Studna's at 632.8 nm (15.070 +
  0.152i), already the lossiest room-temperature set: the others (Green, [Sol. Energy Mater. Sol. Cells 92, 1305
  (2008)](https://doi.org/10.1016/j.solmat.2008.06.009), among them) give k 0.0155-0.0165; theirs would need 0.0235. By
  our sensitivities (d ln ΔT / d ln Im ε 0.80 at the dipole, 0.45 at the quadrupole) the peaks need Im ε × 1.21 and ×
  1.20 (full), one factor, while a factor on everything would need 1.17 and 1.09. Not a hotter silicon: an ε at about
  360 K gives × 1.2 but moves the peaks by -0.8 and -1.1 nm, and ε(T) followed self-consistently overshoots (about 199
  and 794 K); they left thermo-optical effects out (p. 2949). Not the glass's reflection (no reading fits silicon and
  gold together), nor scattered light absorbed in an outer layer (gold 70-150 K high). Between the resonances (smoke; D
  = 187, 200, 250, 262 nm, their curve 28.5, 41.9, 78.4, 60.4 K) theirs is 1.07-1.12 times ours with their ε and
  0.90-0.94 times with Im ε × 1.2. Neither fits alone: about 10% on everything, and more at the dipole.
- **What can differ, 17 December 2026** (no new run). Gold at 150 nm (within 1%) and silicon at the dipole, 160 nm
  (+16.5%), sit on the same contact, and both are isothermal. So their heat path is the same, and no thermal cause
  and no illumination can tell the two apart: what differs is the power absorbed, in silicon. Above 190 nm theirs is
  6-11% above ours in gold and 7-12% in silicon between the resonances, which would also cover the quadrupole's 8.7%;
  only the dipole would then be left (a hypothesis). Their Fig. 6a (350 nm) cannot check it: Mie's Q_abs goes from
  0.16 to 0.64 between 342 and 354 nm, and the 20 nm cut alone lowers our σ_abs there by 32% (order 2). Next: digitize
  both of Fig. 6b's curves and take theirs over ours in silicon and gold at the same D (a workstation).
- **Converged**: from smoke to full the peaks rise by 0.9% and 1.0%; their positions are set by the optics alone.
- **The silicon warning is harmless.** Every solve at 632.8 nm warns that silicon's dn/dT is extrapolated ([Frey 2006](https://doi.org/10.1117/12.672850)'s
  fit starts at 1.1 µm): nothing here uses it; the optics take Zograf's fixed ε.
- **Between Eq. 1's two limits**: at the quadrupole Eq. 1 with Mie gives 3,226 K in air and 24 K in glass; on glass
  495 K. Over air the FEM's largest rise is Eq. 1's to 0.2%: the silicon (k 148) is nearly isothermal.

## A silicon sphere on a membrane: the contact

**Result: pass against the exact answer; explained against the paper.** The membrane follows the radial law to 4e-8 at
smoke and 3.9e-8 at full. Fiedler's contact "area" is π d², d the depth the sphere is sunk (14 December): read so, with
a constant 62 K (B ln 2), ours is 668 and 452 K against their 670 and 450 (full).

**What is modelled.** A silicon sphere of R = 125 nm on a Si₃N₄ membrane 15 nm thick and 10 µm square, in vacuum, heated
evenly by σ_abs I (`benchmarks.fiedler2025`), Fiedler et al.'s model ([ACS Photonics 12, 5668
(2025)](https://doi.org/10.1021/acsphotonics.5c01417), SI Table S1: Si k 148, Si₃N₄ k 32, σ_abs 40,010 nm², 80% of 9.6
mW in a flat spot of radius 600 nm). The membrane a disk of 0.5 µm (a quarter) whose rim carries the rest of the square:
h = k/(r ln(ρ/r)), ρ = 0.539352 L = 5.393526 µm the square's conformal radius from its Green's function (the same to
3e-6 read at L/100, L/333, L/1000); the next term, cos 4θ, is 6e-6 of the first at the rim. Flat: the sphere cut flat, a
disk of the contact's area. Sunk (`fiedler2025.build_sunk`): the sphere pushed d into the membrane, touching on a circle
of radius √(2Rd - d²), 15.8 nm at d = 1 nm. Other faces insulate (no radiation, as theirs). About 7,000 elements at
smoke, the contact's at half its radius; at full order 4, the contact's a quarter, the sphere's and the membrane's
halved. The rises are notes, not pass/fail.

| contact | the rise at 9.6 mW, smoke / full | Fiedler |
| --- | --- | --- |
| sunk 1 nm; with B ln 2 | 605 / 606 K; 668 / 668 K | 668 K (Fig. S9; 670 K in the text, p. 5672) |
| sunk 10 nm; with B ln 2 | 445 K; 508 K | 506 K |
| sunk 30 nm ("2,827 nm²"); with B ln 2 | 390 / 390 K; 452 / 452 K | at least 450 K (Fig. S9) |
| flat 3 nm² | 3,029 / 3,077 K (3,094 at smoke, the contact's elements a quarter, order 4) | 670 K |
| flat 10, 30, 100, 300 nm² | 1,870, 1,272, 899, 709 / 1,897, 1,289, 911, 715 K | 100 nm²: 565 K measured (585 °C) |
| flat 2,827 nm² | 505 / 507 K | at least 450 K |
| the radial law at r = 0.25, 0.4 µm: flat 3 nm² | 1.0e-8, 2.5e-10 / 4.9e-12, 4.8e-13 | |
| the same, flat 2,827 nm² | 4.1e-8, 6.5e-9 / 3.9e-8, 8.0e-9 | |

**14 December 2026, full** (sunk). The 8-thread run in
[A gold sphere in water: the chain](#a-gold-sphere-in-water-the-chain) (987 s).
**12 December 2026, full** (flat). The 8-thread run in
[A silicon sphere on glass](#a-silicon-sphere-on-glass-on-and-off-resonance) (840 s).
**14 December 2026, smoke** (sunk). `fiedler2025.run("smoke")` (42 s). **12 December 2026, smoke** (flat). Office
desktop, 4 threads, `fiedler2025.run("smoke")` (35 s; `pytest -m slow`).

- **Their area is the depth sunk, 14 December 2026.** Fig. S9's areas are π r² for r = 1-15, 20, 25, 30 nm, and
  2,827 nm² is "30 nm buried". B ln 2 = 62 K is a membrane twice as wide as Table S1's 10 µm (not shown). The
  investigator's closed form puts all 18 points of Fig. S9 within 4 K so, and their k_m = 3.2 run (Fig. S13) within
  1%. Their flat-contact reading breaks a bound: with all the heat entering the film inside r the sphere cannot be
  cooler than B ln(ρ/r), and their points are 16-106 K below it. So the 4.5 times is their area's meaning, not the
  contact's physics; their "about 100 nm²" for the measured 585 °C is a contact about 38 nm in radius. In
  `fiedler2025.run` as a note.
- **Small flat contacts are a constriction**: two half-spaces joined by a disk of radius a resist
  (1/k_Si + 1/k_N)/(4a), 9.7 × 10⁶ K/W at 3 nm² (a = 0.98 nm): 2,642 K at 9.6 mW plus the film's spreading (about
  530 K), near our 3,029 K; at 100 nm² 458 K plus the spreading, near our 899 K. Ours converges from below, as a
  conforming mesh must; finer elements away from the contact move it 2e-4.
- **The irradiance** is not stated beyond the spot's radius: 80% of 9.6 mW over π (600 nm)² is 0.68 × 10⁶ W/cm²
  (the paper: 1 × 10⁶ at the substrate); a Gaussian of that 1/e² radius peaks at twice it. The flat spot puts the
  large flat contact 12% above their 450 K, the Gaussian 2.2 times, so the flat one is used.
- **σ_abs**: Mie with `Silicon` (Green 2008: Green, [Sol. Energ. Mat. Sol. Cells 92, 1305
  (2008)](https://doi.org/10.1016/j.solmat.2008.06.009)) at 442 nm gives 37,929 nm², theirs (Green's too, through
  MNPBEM's sphere) 40,010: 5.2% apart, not explained.
- **In time**: with a 3 nm² flat contact the sphere reaches 50%, 63%, 90% of its steady rise after 106, 153 and
  353 ns (63% after 156 ns at full), about ρ c_p V times its thermal resistance (151 ns): it fills as one lump through
  the contact. The lumped heating rate is 20 K/ns at 9.6 mW (30 K/ns at 1 × 10⁶ W/cm²); the paper's "350 K/ns"
  (p. 5672) is likely 35.

## Gold disks on sapphire: cooling through G

**Result: pass against the exact answer and against the paper's FEM.** After one pulse the disk on a perfect sink
follows the exact 1D series to 6.4e-5 (full 3.6e-8); on sapphire the reduced model is the Laplace route's to 1.5e-5
(full 1.2e-5). Their Fig. 4c and 4d are ours to 2.5% and 1.1%, as well as the figures read.

**What is modelled.** Rouxel et al., [J. Phys. Chem. C 124, 15625 (2020)](https://doi.org/10.1021/acs.jpcc.0c04709), p.
15627 (`benchmarks.rouxel2020`): a uniform ΔT₀ in the disk at t = 0 (a flash of 1 fs), the sapphire a half-sphere of 1
µm at T = 0, the disk's free faces insulated (neither is stated in the paper); c_Au = 2.5 and c_Al₂O₃ = 3.1 MJ/(m³ K),
k_Au = 317 and k_Al₂O₃ = 25 W/(m K). A quarter of the disk on a quarter of the half-sphere; order 3, elements h/2 in the
disk and D/8 on the interface, 5,235 unknowns for D = 80 nm, h = 18 nm (full: order 4, the sizes halved, 49,267). The
figures were read at 400 dpi from the article's PDF, each curve by its colour; their dashed sink curves at 2.31 ns read
0.0284 and 0.20 against e^{-t/τ} with τ = c_Au h/G, 0.027 and 0.198.

| what | ours | reference | smoke | full |
| --- | --- | --- | --- | --- |
| the disk on a sink (h = G on its face), h = 18 and 40 nm, mean at 0.1-3 ns | | Σ 2Bi²/(β²(β² + Bi² + Bi)) e^{-β²κt/h²} | 2.2e-7 to 6.4e-5 | 3.6e-8 at most |
| on sapphire, h = 18 nm, D = 80 nm, G = 70: reduced at 0.1, 1, 2.5 ns | | inverse Laplace | 4e-9, 1.9e-7, 1.5e-5 | 7e-9, 3e-7, 1.2e-5 |
| Fig. 4c, G = 70: ΔT/ΔT₀ of h = 18 nm, D = 80 nm at 1, 2, 2.5 ns | 0.2378, 0.0591, 0.0300 | 0.241, 0.0593, 0.0300 | 1.3%, 0.3%, 0.01% | Fig. 4c within 2.5% |
| the same, h = 18 nm, D = 160 nm | 0.2545, 0.0728, 0.0406 | 0.255, 0.0729, 0.0409 | 0.2%, 0.1%, 0.7% | |
| the same, h = 40 nm, D = 80 nm at 1.5, 2, 2.5 ns | 0.3795, 0.2760, 0.2010 | 0.385, 0.280, 0.203 | 1.4%, 1.4%, 1.0% | |
| the same, h = 40 nm, D = 160 nm at 1, 2, 2.5 ns | 0.5362, 0.2961, 0.2213 | 0.550, 0.300, 0.225 | 2.5%, 1.3%, 1.6% | |
| Fig. 4d, h = 40 nm, D = 100 / 140 nm: τ₁ at G = 50, 60, 80, 100 (ns) | 2.139 / 2.176, 1.806 / 1.844, 1.390 / 1.429, 1.141 / 1.179 | 2.139 / 2.173, 1.809 / 1.850, 1.387 / 1.434, 1.139 / 1.185 | within 0.5% | Fig. 4d within 1.1% |
| Fig. 4d, h = 18 nm, D = 100 / 140 nm | 0.962 / 0.980, 0.812 / 0.830, 0.624 / 0.641, 0.511 / 0.527 | 0.971 / 0.991, 0.809 / 0.832, 0.624 / 0.642, 0.512 / 0.529 | within 1.1% | |

- **Full, 12 December 2026.** A workstation, 8 threads.
  `heat_in_time/run_heat_in_time.py --levels full --cases disks membranes --threads 8` (4,073 s for this case).
- **Smoke, 12 December 2026.** Office desktop, 4 threads. `rouxel2020.run("smoke")` (`pytest -m slow`;
  `heat_in_time/run_heat_in_time.py --levels smoke --cases disks`), output
  `heat_in_time_levels-smoke_cases-disks_desktop_20261212_1057.txt` (129 s).

Findings, 12 December 2026 (the same at full in the digits shown):

- **How they fitted τ₁** (inferred, not stated). The paper says only "exponential fits of the FEM-simulated cooling
  dynamics". Of ten fits tried, e^{-t/τ} with its amplitude held at 1, least squares on the normalized mean over
  0-2.5 ns, gives all 16 points within 1.1% (rms 0.4%); the next best within 2.3%; the log of the mean over 0.5-2.5
  ns was up to 19% above Fig. 4d. That fit is `fitted_tau`.
- **Their measured τ₁** ("about 0.7 and 1.7 ns"): at their fitted G (75 at h = 18 nm, 60 at 40 nm) ours are 0.652
  and 0.686 ns for D = 80 and 160 nm, and 1.784 and 1.860 ns: their G fits are consistent with our model too.
- **Fig. 4c's limits.** With no interface the disk falls to 0.005 by 1 ns, with the sapphire a sink to 0.21 (h = 18
  nm): the interface sets the pace, and the sapphire's own resistance lengthens the time to 2.5 ns by 9-11% at D =
  80 nm and 16-21% at 160 nm against the sink's τ = c_Au h/G, as they say.
- **The outer condition** does not matter, as they say: h = k/r at 1 µm instead of T = 0 moves the mean by 2e-9, T = 0
  at 2 µm by 3e-6.
- **Not done**: the measured τ₁ of 60 disks (Fig. 4d, triangles) as context; the biexponential disks.

## A gold disk on a silica membrane under a pulse train

**Result: pass against the exact answer and the paper; explained: the level before each pulse.** The disk on a sink
follows the exact 1D transfer to 2.8e-7 (full 2.2e-11); the reduced model, its periodic sum and the Laplace route agree
to 1.2e-5 (full 5.1e-6). Their Fig. 3 within 4.8%; their level before each pulse, 0.219 of the peak against our 0.090,
is ours with the DC term counted twice (0.216).

**What is modelled.** Panais et al., [J. Phys. Chem. Lett. 14, 5343
(2023)](https://doi.org/10.1021/acs.jpclett.3c00653), pp. 5347-5348 (`benchmarks.panais2023`): a gold disk D = 100 nm, h
= 10 nm on silica h_m = 40 nm thick and D_m = 2 µm across, G = 100 MW/(m² K); c = 2.49 and 1.59 MJ/(m³ K), k = 317 and
1.4 W/(m K); the membrane's faces insulated, its rim at the bath; an 80 MHz train. A quarter, order 3, h/2 in the disk
and D/8 at the interface, 11,006 unknowns, a reduced model of 28 vectors over 1 kHz to 100 GHz (full: order 4, the sizes
halved, 105,709 unknowns, 29 vectors); the periodic state by `ReducedThermal.periodic_source_weighted`. Their convention
is e^{+iωt}, so h̃(f) is the transfer at s = 2πif.

| what | reference | smoke | full |
| --- | --- | --- | --- |
| the disk on a sink: \|h̃\| and arg h̃ at 1 kHz-100 GHz | q/(cs)[1 - G sinh(mh)/(mh(km sinh(mh) + G cosh(mh)))] | 2.8e-7; 1.5e-7 | 2.2e-11; arg at 1 kHz to the nine digits printed |
| h̃ at 1 MHz, 100 MHz, 10 GHz by the reduced model | `thermal.respond` | 8.5e-14, 4.3e-10, 5.7e-10 | 5e-10 at most |
| the centre under the train at 0.1-12 ns, periodic | 400 pulses of the same reduced model | 3.2e-7 | 3.3e-7 |
| two flashes of the train | `thermal.invert` | 1.2e-5 (13 December) | 5.1e-6 |

| what | ours | theirs (read off) | difference |
| --- | --- | --- | --- |
| Fig. 3c: \|h̃\| / \|h̃(1 kHz)\| at 1, 10, 30, 100 MHz, 1 GHz | 0.821, 0.520, 0.383, 0.246, 0.0616 | 0.788, 0.500, 0.369, 0.235, 0.0647 | 3.9-4.8% (full 4.8%) |
| Fig. 3c: arg h̃ at 0.1, 1, 30, 100, 300 MHz, 1 GHz (rad) | -0.045, -0.259, -0.525, -0.701, -0.933, -1.248 | -0.045, -0.269, -0.541, -0.701, -0.935, -1.265 | 0.05-3.8% (full 3.9%) |
| Fig. 3d: the change of \|h̃\| at 1 kHz: G/2, D_m/2, h_m/2, k_m/2 | +0.117, -0.174, +0.758, +0.877 | 0.116, 0.173, 0.759, 0.878 | within 0.8% (in size) |
| Fig. 3d: the same at 80 MHz, G/2 and k_m/2 | 0.295, 0.231 | 0.295, 0.228 | 0.05%, 1.1% (full: the changes within 1.2%) |
| Fig. 3f: ΔT' of the reference at 0.5, 1, 1.5, 2, 2.4 ns | 0.397, 0.234, 0.163, 0.125, 0.105 | 0.403, 0.229, 0.164, 0.125, 0.106 | within 2.3% |
| Fig. 3f: G/2, k_m/2, h_m/2 at 0.5-2.4 ns (11 points) | | | within 2.9% (full 2.9%) |
| Fig. 3e: T just before a pulse over T just after: reference, D_m/2, h_m/2, k_m/2 | 0.090, 0.064, 0.168, 0.184 | 0.219, 0.255, 0.343, 0.362 | explained (below) |
| the same with the DC term counted twice, their "D_m/2" as 2 D_m (full the same) | 0.216, 0.253, 0.339, 0.359 | 0.219, 0.255, 0.343, 0.362 | |

- **Full, 14 December 2026.** A workstation, 8 threads. `heat_in_time/run_heat_in_time.py --levels full
  --cases zograf membrane membranes nitride rod baffou` (1,960 s);
  the sink, `respond` and the two flashes from that morning's 16-thread run, the figures from 12 December.
- **Smoke, 14 December 2026.** Office desktop, 4 threads. `panais2023.run("smoke")` (87 s); the rest from 12
  December (`--levels smoke --cases membranes`, 45 s), the two flashes from 13 December
  ([Review of the heat-in-time and nanoparticle code](solvers-forms-and-code-review.md#review-of-the-heat-in-time-and-nanoparticle-code)).

Findings:

- **The DC term counted twice (explained), 14 December 2026.** Their h̃(f) is ours (Fig. 3c-d), so the level before each
  pulse differs after h̃. A one-sided spectrum doubles n ≥ 1 for the partners at -n; doubling n = 0 too adds the
  period's mean M = f_rep E h̃(0) to the curve, (ΔT + M)/(ΔT(0⁺) + M) (`panais2023.doubled_dc`): their Fig. 3e. Their
  green "D_m/2" curve is 2 D_m: in Fig. 3d it changes |h̃| by +17.3%, ours by -17.4%, and a rim brought nearer can only
  lower it. Ours keeps the mean (the period's mean over f_rep E h̃(0) is 1.0001), so the doubling is theirs. Not the
  membrane's size: the slow part grows with ln(D_m), and their 2023 and 2024 levels would need D_m about 36 and 7 µm.
  Their measured membrane offsets are "0 to 0.15" (p. 5346), ours 0.09.
- **Fig. 3c's modulus** is read about 4% off: from 1 MHz on the reference's line shows only its lower edge. Its
  phase agrees to 0.05% at 100 MHz.
- **Not done**: Fig. 3d's phase changes; their Fig. 4 (the measured disks on 40 nm silica and 50 nm Si₃N₄, fitted G
  and k_m) as context.

## A gold disk on 15 and 50 nm silicon nitride

**Result: pass against the exact answer and the paper's cooling; explained: the level before each pulse.** On the bare
membrane their Eq. 1 is ours to 4.2e-4 (full 6.3e-5); the reduced model is the Laplace route's to 1.5e-5 (full 9.2e-7).
One pulse matches their Fig. 3a within 1.9%; their ΔT' under the train is 4% above ours, not explained. Their level
before each pulse, 0.50 for 15 nm, is ours with the DC term counted twice (0.491).

**What is modelled.** Panais et al., [Nanoscale 16, 12071 (2024)](https://doi.org/10.1039/d4nr01060d), Methods §4.4
(`benchmarks.panais2024`): the disk of Panais 2023 (D = 100 nm, h = 10 nm) on Si₃N₄ membranes 15 and 50 nm thick, D_m =
2 µm, the rim at the bath, the faces insulated; c = 2.49 and 2.13 MJ/(m³ K), k_Au = 317 and their fitted k_m = 1 W/(m
K), G = 150 MW/(m² K) for both thicknesses (`panais2023.build` with the membrane's material). The bare membrane: a flash
of 1 J spread evenly over a disk of radius 50 nm on its top face, the footprint's column meshed at 6 nm (√(κt) is 7 nm
at 0.1 ns); 2,900 and 2,700 unknowns, 7,500 and 16,000 with the column refined. The disk: 11,035 and 12,576 unknowns, 29
and 30 vectors. Full: order 4, the sizes halved, the bare membranes 64,578 and 190,754 unknowns, the disk 112,701 and
107,999. Figures read at 400 dpi from the article's PDF, each curve by its colour, the dashed ones only where both
curves of a colour show.

| what | ours | theirs | smoke | full |
| --- | --- | --- | --- | --- |
| bare 15 nm: the footprint's centre at 0.1, 0.3, 1, 3, 10 ns | | (1/ρc)(1 - e^{-a²/4κt})/(πa²) × (1/h_m)(1 + 2Σ e^{-n²π²κt/h_m²}) | 4.2e-4, 1.4e-6, 2.3e-5, 1.5e-5, 1.1e-5 | 2.2e-5 at 0.1 ns, 6.3e-5 at most (both) |
| bare 50 nm, the same | | | 9.0e-5, 4.9e-5, 4.2e-5, 1.0e-4, 5.8e-5 | |
| the disk on 15 nm: its mean at 0.1, 1, 10 ns by the reduced model | | `thermal.invert` | 4e-9, 1.9e-7, 1.5e-5 | 3.5e-9, 1.4e-7, 1.3e-5 (12 December); 9.2e-7 at 10 ns (14 December) |
| Fig. 3c: Q_max, 15 nm, at 0.1, 10 ns | 0.719, 0.096 | 0.72, 0.1 | within the rounding | each figure value within 1e-3 of smoke |
| Fig. 3c: Q_max, 50 nm, at 0.1, 1, 10 ns | 0.719, 0.228, 0.030 | 0.72, 0.23, 0.03 | within the rounding | |
| Fig. 3a: 15 nm, one pulse, at 0.25, 0.5, 1, 1.5, 2, 2.5, 2.9 ns | 0.535, 0.408, 0.322, 0.280, 0.250, 0.226, 0.211 | 0.540, 0.410, 0.316, 0.275, 0.249, 0.224, 0.208 | within 1.9% | |
| Fig. 3b: 15 nm, ΔT' under the train at 1.5, 2, 2.5, 2.9 ns | 0.266, 0.232, 0.204, 0.186 | 0.278, 0.242, 0.214, 0.194 | -4.4% | |
| Fig. 3b: 50 nm, the same at 1, 1.5, 2, 2.5, 2.9 ns | 0.225, 0.156, 0.118, 0.093, 0.080 | 0.234, 0.163, 0.122, 0.098, 0.083 | -3.4% to -4.9% | |
| Fig. 3a: 15 nm under the train, before the pulse, at 1 and 2.9 ns | 0.295, 0.515, 0.426 | 0.499, 0.659, 0.594 | explained (below) | 0.295 before the pulse |
| the same with the DC term counted twice | 0.491, 0.650, 0.585 | 0.499, 0.659, 0.594 | | the same to three digits |

- **Full, 14 December 2026.** A workstation, 8 threads; in the run of Panais 2023's note above (1,961 s for
  this case, pass): the DC term counted twice, and the routes 9.2e-7 at 10 ns.
- **Full, 12 December 2026.** The workstation, 8 threads.
  `heat_in_time/run_heat_in_time.py --levels full --cases nitride setoura --threads 8` (2,257 s for this case): the exact
  checks, the routes' 1.3e-5 that set the full tolerance to 3e-5 (it failed the provisional 1e-5), the figures.
- **Smoke, 12 December 2026.** Office desktop, 4 threads. `panais2024.run("smoke")` (`pytest -m slow`;
  `heat_in_time/run_heat_in_time.py --levels smoke --cases membranes nitride`), output
  `heat_in_time_levels-smoke_cases-membranes,nitride_desktop_20261212_1305.txt` (50 s).

Findings:

- **The DC term counted twice (explained), 14 December 2026**, as for Panais 2023: the table. Their own measurements
  side with ours: their model's level before each pulse is "higher by about 50%" than the measured 0.30-0.35 (p.
  12074), which they lay on cooling by the air. ΔT' 4% below theirs is not explained by it (the DC term leaves ΔT'
  unchanged). At full, 50 nm: 0.242, 0.413, 0.303 (ours 0.109, 0.310, 0.181). In `panais2024.run` as a note.
- **Fig. 3c at 15 nm and 1 ns** prints 0.34; ours is 0.322 and their own Fig. 3a's dashed curve 0.316 there, so that
  one is left out (a note in the report).
- **Fig. 3b's dashed curves** ("without repetition") lie below the solid ones, 0.141 at 2.9 ns for 15 nm, but the same
  curve in Fig. 3a is 0.208 there (ours 0.211): not compared.
- **Through the depth at 1 ns**, 0.1 µm beyond the disk's edge, the bottom face is at 0.997 of the top for 15 nm and
  0.466 for 50 nm (full; smoke 0.994 and 0.370, a point value where the smoke mesh is coarse): their "at t = 1 ns the
  temperature profile has become independent of depth" for 15 nm, not for 50.
- **Not done**: the maps of Fig. 3c beyond Q_max.

## A gold rod on quartz in air

**Result: pass against the exact answer; explained against the paper.** An isothermal rod on a sink cools as e^{-t/τ₀}
to 1.4e-4 (full 5.6e-6); on quartz the reduced model is the Laplace route's to 8e-5 (full 2.6e-5). With their G_s ours
is 0.330 ns against their 0.391: their thin-shell Eq. 3, on a shell that is not thin, makes their 140 MW/(m² K) a 115.1.

**What is modelled.** After Park et al., [J. Phys. Chem. C 116, 26335 (2012)](https://doi.org/10.1021/jp308130d)
(`benchmarks.park2012`): a gold nanorod 11 x 44 nm lying on crystalline quartz, cooling after a pulse through G_s = 140
MW/(m² K) on a contact strip of width w = 5.5 nm (their Eq. 3), c_Au = 2.48 MJ/(m³ K), the air left out (their G_f is 4
± 4). A quarter of the rod (mirrors across and along it) cut flat 0.74 nm up to the strip, on a quartz half-sphere of 1
µm held at the bath (`Quartz()`, k = √(k∥ k⊥) = 8.7 W/(m K), c = 1.97 MJ/(m³ K)); order 3, the rod's elements r/2, the
strip's w/4; 10,841 unknowns, 23 vectors (full: order 4, the sizes halved, 65,073 unknowns, 23 vectors). The sink check
normalises by the flash's rise 1/(cV) (since 13 December). Their Fig. 8a read at 400 dpi: the fitted line (red) through
their data.

| what | ours | reference | difference |
| --- | --- | --- | --- |
| the isothermal rod (k_Au 10³ times) on a sink: ΔT/ΔT₀ at 0.03-1.5 ns | | e^{-t/τ₀} | 2.9e-6 to 1.4e-4 (smoke, 13 December); full 5.6e-6 at 1.5 ns |
| on quartz: the rod's mean at 0.03, 0.3, 1, 1.5 ns by the reduced model | | `thermal.invert` | 8.7e-10, 7.1e-8, 4.4e-6, 8.0e-5; full 5.5e-9 at 0.03 ns to 2.6e-5 at 1.5 ns |
| on quartz, G_s = 140: τ fitted over 30-1500 ps (their window) | 0.330 ns | 0.391 (their line) | -16% |
| the same before and after 765 ps | 0.326, 0.336 ns | 0.381, 0.402 | |
| G_s that gives τ = 0.391 ns over 30-1500 ps | 116 MW/(m² K) | 140 ± 14 | -17% |

τ, its parts and the fitted G_s are the same at full.

- **Full, 14 December 2026.** A workstation, 16 threads; the run of the cases the review changed
  (`heat_in_time/run_heat_in_time.py --levels full --cases slab radiating mie substrate baffou zograf membranes rods
  blocks`): the sink 5.6e-6 at 1.5 ns.
- **Full, 12 December 2026.** The workstation, 8 threads.
  `heat_in_time/run_heat_in_time.py --levels full --cases rods --threads 8` (1,940 s): the routes and τ.
- **Smoke, 13 December 2026.** Office desktop, 4 threads; the review's rerun of `park2012.run("smoke")`
  ([Review of the heat-in-time and nanoparticle code](solvers-forms-and-code-review.md#review-of-the-heat-in-time-and-nanoparticle-code)). First run 12
  December (`pytest -m slow`; `heat_in_time/run_heat_in_time.py --levels smoke --cases rods`, output
  `heat_in_time_levels-smoke_cases-rods_desktop_20261212_1329.txt`, 110 s, most of it the search for G_s).

Findings:

- **Park's G_s is a thin-shell formula (explained), 14 December 2026.** Their Eq. 3 turns the shell's conductivity Λ₁
  into G_s = Λ₁ 2πr/(h w) with r = 0.15 and h = 0.05 nm, for a shell from 0.10 to 0.15 nm (p. 26338); its
  conductance per length is 2πΛ₁/ln 1.5 exactly. Their model's conductance is so 0.822 of the reported: 140 → 115.1
  MW/(m² K), against the 116 that gives their τ in ours (0.8%). Arithmetic only; in their own model (no quartz) it
  moves τ about 80% of the way to their 0.391 ns, the quartz in ours the rest.
- **The quartz** adds 11% to τ₀ (0.330 against 0.297 ns) and bends the decay a little (0.326 to 0.336 ns).
- **The sink's error grows with time** as a rate error of 3e-5: the curved mesh's volume over strip area against the
  exact cylinder's. The real gold (k 317, G_s r/k = 2.4e-3) is 0.57% above the exponential at 1.5 ns (full +5.56e-3).
- **Not done**: the air (G_f and k_air) and the rods' 5% coverage; rods in liquids (their G_f), whose decay is not one
  exponential.

## A silicon nanoblock cooling on quartz

**Result: pass** for the two routes; against the paper explained for Fig. 3, not reproduced for Fig. 4b. Cooling, the stepper from
a warm start is the reduced model's impulse response to 2.8e-7 (full 5.9e-7); under CW light the crossing of the sampled
curves is the direct solves' to 3.6e-4 (full 6.0e-4). With Table 1 read as curves in T, ours follows their Fig. 3 within
9% (11.5% at 170 nm). The paper puts the blocks on fused quartz. On it, their Fig. 4b cools faster than ours, as on
crystalline quartz: not reproduced.

**What is modelled.** Duh et al., [Nat. Commun. 11, 4101 (2020)](https://doi.org/10.1038/s41467-020-17846-6), Methods
pp. 7-8 and Table 1 (`benchmarks.duh2020`, `duh2020_steady`), Table 1 read as curves in T: silicon's k from 266 W/(m K)
at 200 K to 22.7 at 1500 K, ρ c_p held at 2329 x 712; the quartz along NSRDS-8's fused quartz (Powell, Ho & Liley,
Thermal Conductivity of Selected Materials, [NSRDS-NBS 8 (1966)](https://doi.org/10.6028/NBS.NSRDS.8), Table 14) with
Table 1's ρ 2648 and c_p 739 (`duh2020.table1_quartz`); the air under light along Lemmon & Jacobsen 2004 ([Int. J.
Thermophys. 25, 21 (2004)](https://doi.org/10.1023/B:IJOT.0000022327.04529.f3)) (`AIR_THERMAL_SETS["lemmon2004"]`); the
oil 1050, 1760, 0.14 held. Crystalline quartz, k = √(k∥ k⊥) = 8.7 W/(m K), is a variant in the notes
(`quartz("crystalline")`).

- **Cooling** (Fig. 4b): a block 290 x 290 nm, 150 nm high, on quartz in oil, from 1500 K in a bath at 300 K. A
  quarter of it on a quartz half-sphere of 1 µm under an oil half-sphere, T = 0 on both; order 3, 5,656 unknowns
  (full: order 4, the sizes halved, 45,934 unknowns, 28 vectors). The warm start (`thermal.transient(...,
  initial=...)`) is projected in the heat capacity; the mesh puts 4.4% of its heat outside the block (full 1.5%), so
  the first 0.1 ns is mesh-limited ([Heat in time against exact answers](heat.md#heat-in-time-against-exact-answers)).
- **Under CW light** (Fig. 3): blocks 100, 170 and 190 nm wide, 150 nm high, on quartz (index 1.46) in air under 561
  nm light; silicon's index by their Eqs. 1-2 (n = 2.88e-4 (T - 300) + 3.98, k = 1.04e-2 e^{T/353}) at one temperature
  for the block, Q = I C_abs / V uniform in it. Air and quartz to λ/4 beyond the block, a PML 3λ/4 thick; order 3
  (full 4, H/6 in the block); h = k/r outside. `thermal.particle.particle_states` gives every steady state as the
  crossings of σ_abs(T) (12 solves, 300-1400 K) with ΔT(P) sampled every 100 K (`tests/test_thermal.py`).

| what | smoke | full | reference |
| --- | --- | --- | --- |
| cooling, constants at 300 K: the stepper against the reduced model's impulse at 0.1, 1, 7.5 ns | 2.1e-8, 5.6e-8, 2.8e-7 | 1.7e-8, 7.5e-8, 5.9e-7 | Σ φ_k β_k E e^{-λ_k t} |
| under light, 190 nm at 3 mW/µm²: the crossing against direct solves (K) | 149.57 against 149.51, 3.6e-4 | 153.59 against 153.50, 6.0e-4 | the root of T - T₀ - ΔT(I σ(T)) |
| Fig. 3, 190 nm at 2, 4, 5, 6, 7 mW/µm²: ΔT (K) | 87, 238, 378, 573, 707 | 89, 245, 392, 586, 714 (+4.7% to -6.7%) | 85, 231, 363, 628, 716 |
| Fig. 3, 170 nm at 2, 4, 5, 7.3 mW/µm² | 48, 119, 176, 561 | 49, 124, 184, 578 (+11.5% at 5, -11.5% at 7.3) | 52, 118, 165, 653 |
| Fig. 3, 100 nm at 2, 4, 5, 6, 7 mW/µm² | 74, 167, 220, 280, 345 | 77, 173, 228, 290, 357 (+5% to +8.8%) | 71, 159, 217, 270, 333 |
| Fig. 4b, Table 1's quartz: the block's mean at 0.1, 1, 3, 6 ns (K) | 1010, 740, 527, 388 | 1037, 741, 531, 392 | their colours 771, 379, 150, 31 |
| the same, their colours as c (ours - m): c, m, the largest misfit | 1.148, 382 K, 50 K | 1.128, 383 K, 34 K | |
| the same, their ΔS/S over our ΔT (%/K) | -0.0155 to -0.0040 | -0.0153 to -0.0039 | |
| Fig. 4b, crystalline quartz: c, m, the largest misfit | 0.891, 125 K, 29 K | 0.877, 125 K, 18 K | |
| the same, their ΔS/S over our ΔT (%/K) | -0.0169 to -0.0100, settling | -0.0166 to -0.0098 | |

Fig. 3 and 4b are read off the dots' colours on their bars. No block is bistable, in ours or in theirs.

- **Full, 14 December 2026.** A workstation, 8 threads. `heat_in_time/run_heat_in_time.py --levels full
  --cases nanoblock blocks claw heat` (3,928 s the blocks).
- **Smoke, 14 December 2026.** Office desktop, 4 threads. `duh2020.run("smoke")` (39 s),
  `duh2020_steady.run("smoke")` (448 s) (`pytest -m slow`).

Findings, 14 December 2026:

- **On Table 1's curves.** By their refs. 42-46 its k ranges are the ends of curves in T: air's 0.026-0.094 W/(m K) is
  Lemmon & Jacobsen 2004 from 295 to 1548 K, quartz's 1.29 NSRDS-8's clear fused quartz at 255 K and its 11.52 near
  1700 K on that curve extrapolated (NSRDS-8's crystalline quartz along c, 11.6 W/(m K) at 273 K, is also near).
- **Fig. 3 with air and quartz along their curves (explained): their surroundings conduct more as they heat.** Along the
  curves the block's R (mean rise over power) falls to 0.80 of its linear value at a mean rise of 552 K, theirs through
  our σ_abs(T) likewise (190 nm: 0.76 at 690 K); held at 300 K ours was up to 2.4 times theirs. The rest lies within the
  spread of our readings of the figure (628 against 557-565 K for 190 nm at 6 mW/µm²; 653 against 562 for 170 nm at
  7.3). On crystalline quartz the blocks rise five to thirteen times less (190 nm: 13 K at 2 mW/µm², 50 at 7), so Fig. 3
  rules it out.
- **Fig. 3's colour scale: their colours are their ΔT for 190 nm** (arXiv
  [2001.08421v1](https://arxiv.org/abs/2001.08421v1), p. 8): their S/I read through our σ_sca(T) gives 362, 565, 697 and
  723 K at 5, 6, 7 and 7.25 mW/µm², their colours 359, 557, 690 and 715. For 170 nm their S/I rises to 3.1 times where
  our σ_sca(T) peaks at 1.69: their scattering model for it is not ours. For 100 nm their heights and colours disagree
  (their S/I gives 282-530 K at 4-7 mW/µm², their colours 160-327).
- **Fig. 4b's colour scale: it spans their data's range.** Its dots' heights, ΔS/S
  ([2001.08421v1](https://arxiv.org/abs/2001.08421v1), p. 10; `duh2020.FIG4B_DSS`), go from -17.65% at 0.1 ns to -1.24
  at 7.5, while the colours at 7-7.5 ns are the bar's "0": read as ΔT, a ΔS/S of -1.1% at ΔT = 0. Read as c (ours - m)
  they are our curve (table). The time axis is as published (the correction, [Nat. Commun. 11,
  5136](https://doi.org/10.1038/s41467-020-19073-5), changed only s to ns). Notebook 12, "Their colour scale", draws
  both.
- **The substrate is fused quartz, 17 December 2026.** Read again, the paper settles it:
  - Their FDTD takes the quartz's index as 1.46 (Methods, p. 7). Fused silica's is 1.46; crystalline quartz's ordinary
    index is 1.54.
  - Each k range of Table 1 starts at its lowest temperature (silicon 260-20, air 0.026-0.094), and quartz's starts at
    fused silica's 1.29.
  - Ref. 45 ([Zeller & Pohl 1971](https://doi.org/10.1103/PhysRevB.4.2029)) is on non-crystalline solids.
  - The wafer is Shin-Etsu's silicon on quartz, bonded below 1000 °C (Methods, p. 7). Crystalline quartz would pass
    its α-β transition at 573 °C (our reading: Shin-Etsu's quartz is synthetic fused silica).

  Only Table 1's ρ, 2648 (crystalline quartz's; fused silica's is 2200), and the caption's "~1 ns" point the other
  way. Fused quartz stays the reference (`duh2020.quartz()`), and crystalline is a note.
- **Fig. 4b on fused quartz: not reproduced.** Their caption's "relaxation lifetime of ~1 ns" points
  to crystalline quartz, which their Fig. 3 rules out (above): their two figures may not share a quartz, or Table 1 does
  not give Fig. 4b's. Read as labelled (a sweep at smoke, `heat_in_time/sweep_duh_fig4b.py`), neither the domain (from R
  = 0.4 µm on nothing moves by more than 2%), quartz all round, the oil ten times Table 1's, nor silicon's ρc_p halved
  brought it closer: hence the colour scale. Their ΔS/S is converted from T with silicon's index at 785 nm (Methods,
  ref. 47), near a scattering peak of the 290 nm block in oil (Supp. Fig. 12): it need not be linear in ΔT. Fitted with
  ΔS/S = A (e^{ΔT/T₀} - 1), our ΔT on fused quartz gives A = -0.55%, T₀ = 284 K (rms 5% in log; Eq. 2's 353 K is near),
  crystalline -6.8%, 758 K (2%); linear fails for both (58%, 23%). Neither this nor the colour fit (a lumped block with
  τ 1-5 ns fits within 12-34 K) decides.
- **The block's optics at 785 nm, 15 December 2026** (smoke, office desktop, 4 threads, 43 minutes; a script not kept in
  the repo): the block in oil in a plane wave, silicon's n and k at T from Jellison & Modine ([J. Appl. Phys. 76, 3758
  (1994)](https://doi.org/10.1063/1.357378); the fit's constants typed in, not checked against the paper). Its σ_sca
  rises with ΔT (+18% at 800 K), the opposite of their signal; the light scattered back into an NA 1.4 objective falls
  (-0.5% at ΔT 300 K, -36% at 1200 K), their sign. Through our ΔT against their dots: crystalline quartz within 2.8
  points of ΔS/S rms, fused 5.1; with a free scale fused within 0.35 (× 0.62; exponent 2.69 against the 2.47 their dots
  need), crystalline 2.0 (× 0.81). So their signal behaves as backscatter: fused fits its shape, crystalline its size;
  not decided by the signal, and the substrate is fused (above). At 300 K our σ_sca falls through 785 nm (0.449 µm² at 700 nm, 0.286 at 785) with no peak near 790 nm as
  their Supp. Fig. 12 has, and below ΔT 300 K the backscatter rises first (+0.66% at 100 K), so a dot gives no single
  ΔT.
- **Held at the data's ends.** On Table 1's curves the cooling block sits on held constants at 13.7% of its vertices (up
  to 2110 K, silicon's data ending at 1681 K) and the quartz at 2.3% (down to -38 K), the projected start's ringing
  ([Heat in time against exact answers](heat.md#heat-in-time-against-exact-answers)).
- **The oil cannot close it**: at 0.07 and 0.016 (smoke) the block's mean at 1 ns is 777 and 818 K against 740. Table
  1's oil has no source in hand (Lange's Handbook of Chemistry, 17th edn. (2016), ref. 44; the CRC Handbook, ref. 46,
  not read).
- **Switched on** (`thermal.particle.particle_transient`, notes): with k held at 300 K its rise at 10 µs is above the
  crossing's (full 173 and 676 K against 154 and 392 at 3 and 5 mW/µm²); its times to 63% (62 and 287 ns at smoke) are
  the held model's. `tests/test_thermal_time.py` checks it.
- **Not done**: Tseng's bistable window (Tseng et al., [arXiv:2307.01490 (2023)](https://arxiv.org/abs/2307.01490); its
  SI).
