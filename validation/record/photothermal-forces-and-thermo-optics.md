# Photothermal forces and thermo-optics

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

The photothermal force and its backaction, the devices of papers that publish their simulations, and the thermo-optic
nonlinearity. The scripts are in `photothermal/`. The
reference values are in [BENCHMARK_DATA.md, Part
5](../../phofo_sim/benchmarks/BENCHMARK_DATA.md#part-5-photothermal-forces-heat-and-thermo-optics).

## The photothermal force and its backaction against exact answers

**Result: pass.** The photothermal force reproduces the static thermal displacement mode by mode to 1e-6, and the
thermal modes add up to the direct force to 1e-4. Thermoelastic damping, the same path run backwards, is within 6% of
Lifshitz and Roukes ([PRB 61, 5600 (2000)](https://doi.org/10.1103/PhysRevB.61.5600)) on three clamped beams, converged.
The backaction formulas give the textbook radiation-pressure damping to 1e-12 and the unresolved-sideband photothermal
damping to 1e-2. The thermo-optic dressing (Primo SI §S3 A) is the stability slope of the thermo-optic steady states
at Ω = 0 to 1e-6, and a cavity driven in time by a modulated laser follows it to 1e-5.

**24 November 2026.** A workstation, 32 threads, in the run of the section above (the thermoelastic
damping); the modal identity and the backaction formulas are in `tests/test_photothermal.py`.

**Thermoelastic damping** (`benchmarks.thermoelastic_damping`): a heat source iΩ T₀ α tr(σ^x) from the mode's own
strain, the temperature it drives, and the force that temperature puts back on the mode; Q⁻¹ = \|Im F\| / (k_eff x).
Silicon beams clamped at both ends, Δ_E = 1.563e-4, order 3; Zener's single-mode form ([Phys. Rev. 52, 230
(1937)](https://doi.org/10.1103/PhysRev.52.230)) beside them:

| L (µm) | Ωτ | f (MHz), Euler's | Q⁻¹ | Lifshitz–Roukes | difference | Zener |
| --- | --- | --- | --- | --- | --- | --- |
| 15 | 3.03 | 16.976 (17.064) | 4.923×10⁻⁵ | 4.650×10⁻⁵ | +5.9% | 4.656×10⁻⁵ |
| 26 | 1.01 | 5.673 (5.679) | 7.587×10⁻⁵ | 7.726×10⁻⁵ | −1.8% | 7.816×10⁻⁵ |
| 45 | 0.34 | 1.896 (1.896) | 4.574×10⁻⁵ | 4.682×10⁻⁵ | −2.3% | 4.743×10⁻⁵ |

Full (0.15 µm, 4,214 to 14,169 thermal unknowns) is within 6e-4 of smoke (0.25 µm). The shortest beam is the
furthest from both: also from Euler's frequency, so from the thin-beam picture behind Lifshitz and Roukes.

- **The modal identity**: on a heated bar, the static thermal displacement projected on each mechanical mode n is f_n /
  (m_n Ω_n²) to 1e-6. The volume-only force (−∇·(C : αT), without the surface traction) does not reproduce it. A mode
  odd under a mirror plane feels no force. The thermal modes add up to the direct force to 1e-4, each with Im / Re =
  Ωτ_k to 1e-9.
- **The backaction formulas** (`backaction`): radiation pressure alone is the textbook damping to 1e-12 and cools on the
  red side; one thermal time gives the unresolved-sideband photothermal damping of Metzger & Karrai ([Nature 432, 1002
  (2004)](https://doi.org/10.1038/nature03118)) and Favero & Karrai ([Nat. Photon. 3, 201
  (2009)](https://doi.org/10.1038/nphoton.2009.42)) to 1e-2; its sign follows the argument of the photon number n(Δ), to
  2e-2 at Ω / κ = 1e-3.
- **The thermo-optic dressing, 15 December 2026** (`om.dressing`, `backaction(..., dressing=)`; office desktop,
  `tests/test_photothermal.py`). The heat also shifts the cavity, which changes the photons again: every response of the
  photons, and so both self-energies, is divided by 1 + D(Ω), D = −s(Ω) ħω₀ κ_abs n Ψ(Ω, Δ), with s(Ω) the thermo-optic
  shift per absorbed watt at Ω (Primo SI Eqs. S48-S50, derived again here: the SI's formulas lose their symbols in the
  PDF's text). On [Carmon 2004](https://doi.org/10.1364/OPEX.12.004742)'s cavity at its triplet (Q 1.2×10⁵, +0.56 Å): at Ω = 0, 1 + D is the slope of P − P_abs(P)
  by which `thermo_optic.steady_states` calls a state stable, to 1e-6 (0.968, −5.621 and 6.904 for the cold, middle and
  warm states; the middle one unstable). A laser whose detuning is modulated at Ωτ = 1 around the warm state, integrated
  in time by `thermo_optic.scan`, moves the cavity by D / (1 + D) of the modulation, to 1e-5 (D = 2.95 + 2.95i; also at
  Ωτ = 0.3 and 3 in a script not kept).

## Jansen 2026 zipper

**Result: pass.** At full level the thermal times are within 0.1% of the group's earlier model, the force of each
thermal mode 0.99 of that model's, \|Ωτ_eff\| within 0.3% of the paper's, and the photothermal damping per photon +2.2%
and +3.2% from the paper's Fig. 2f (radiation pressure +4.7% and +6.9%). The thermo-optic shift per absorbed watt
is that model's to 5e-4, and each thermal mode's G_θ,k R_th,k to 0.1–0.5%. \|g0\|/2π at A = +1, the device as
fabricated, is 136.7 kHz for the paper's simulated 134.1 (+2.0%). Full is within 1% of smoke.

**21 December 2026, with g0 at A = +1.** A workstation, 8 threads, both levels (3 and 12 minutes). `run` now also
compares \|g0\|/2π at A = +1, the YF4 device as fabricated, with the paper's simulated 134.1 kHz (SI Table S3;
tolerance 5% at smoke, 3% at full): 137.5 kHz at smoke (+2.5%), 136.7 at full (+2.0%). Every number of the table
below that this script prints comes back in each digit. A = −1 and 0 are YF4 with its tethers moved, not the
paper's devices of those A (other gaps), so their g0 is not compared.

**22 December 2026, with p12 as printed.** The photoelastic constant p12 is Biegelsen's 0.0093 (it was 0.0094). A
desktop computer, 4 threads, smoke with the light over 8 holes, A = −1 and +1, 2 minutes: passed. On the same modes
g0 moves by 9e-7 and 2e-6 (relative; the photoelastic part is 0.2 and 0.04 kHz of 134.5 and 137.2 kHz), so the
numbers above and below stand. Full was not run again.

The same device in `examples/devices/zipper.ipynb`, at smoke with silicon at room temperature (the same
workstation, 97 s): the optical mode at 193.08 THz; \|g0\|/2π 730 kHz with the 5.139 GHz breathing mode (MB 54, PE
676) and 128.2 kHz with the 5.508 MHz bending mode (all of it MB). Not compared with the paper, whose constants are
those of 30 K.

**24 November 2026.** A workstation, 32 threads. `photothermal/run_jansen2026_zipper.py --level smoke` and
`--level full` (its comparison per thermal mode with the group's earlier table is not included). The YF4 zipper of
Jansen, Kersul & Verhagen, [ACS Photonics (2026)](https://doi.org/10.1021/acsphotonics.5c03092), from the fabrication
design file, with its tethers moved to A = −1, 0 and +1, and silicon at 30 K as in the paper's simulation (k 23.01 W/(m K),
c_p 17.13 J/(kg K), α −5.33×10⁻⁸ 1/K; BENCHMARK_DATA.md, [Jansen, Kersul and
Verhagen](../../phofo_sim/benchmarks/BENCHMARK_DATA.md#jansen-kersul-and-verhagen-acs-photonics-2026-doi-101021acsphotonics5c03092-with-si)).
Full: 1.85M optical and 98,055 thermal unknowns.

| at full | A = −1 | A = 0 | A = +1 | reference |
| --- | --- | --- | --- | --- |
| f_m (MHz) | 5.6100 | 5.2226 | 5.5041 | |
| g0/2π (kHz) | 134.0 | 139.1 | 136.7 | 134.1 at A = +1 (SI Table S3, simulated) |
| R_th (K/W) | 3.912×10⁶ | 3.908×10⁶ | 3.931×10⁶ | |
| \|Ωτ_eff\| | 9.557 | 4.202 | 10.071 | 9.58 (the Fig. 2f file), 10.1 (paper) at A = ±1 |
| δΓ_pt/2π per photon (Hz) | −0.653 | −0.016 | +0.618 | −0.639, −0.01, +0.599 |
| δΓ_rp/2π per photon (Hz) | −0.0586 | −0.0588 | −0.0599 | −0.056 |
| thermo-optic shift per W, our 50 modes / the earlier model's | 1.0005 | 1.0004 | 1.0005 | |

- **The thermal modes**: τ_1, τ_2 and τ_44 at A = −1 are 490.78 ns, 42.73 ns and 66.17 ps, for 490.5, 42.7 and 66.1
  (+0.06%, +0.07%, +0.10%). At A = ±1 the force of each of the first 12 modes is 0.99 of the earlier model's, as is
  their sum: ours uses Lyon's α (Lyon et al., [J. Appl. Phys. 48, 865 (1977)](https://doi.org/10.1063/1.323747)), 0.75%
  below the fit in the models. At A = 0 the force nearly cancels (Im f_pt / ħG_x = 0.0015); there single modes differ by
  up to 35% and the sum is 1.10 of the earlier model's, a small difference of large parts. A = 0 is not compared.
- **G_θ,k per thermal mode** depends on how the mode is normalized (its largest temperature), the product G_θ,k
  R_th,k does not: the products agree to 0.1–0.5%, while G_θ,2 and G_θ,3 alone are 0.82 and 0.91 of the earlier model's,
  and some modes have the opposite sign (a mode's sign is arbitrary).
- **Smoke** gives the same to 1%: \|Ωτ_eff\| 9.560 and 10.073, δΓ_pt −0.656 and +0.621 Hz, δΓ_rp −0.0592 and
  −0.0606 Hz. Earlier smoke runs on
  the office desktop: `jansen2026_zipper_desktop_*.txt`.

## Primo 2021 disk

**Result: pass, but for the first thermal time.** At full level the imaginary photothermal force on the 230 MHz
breathing mode is +2.5% from the one recomputed from the paper's data, its volume and surface parts −1.2% and
−0.8%. It converges over the thermal modes as Fig. 2b does (2.02, 0.975 and 1.000 of the direct force with 1, 6 and
40 modes; Primo 2.04, 0.975, 1.000), and G_θ,1 is +3.2% from Primo's simulation. τ_1 is 2.990 µs for 2.676 (+12%), the
same at smoke: explained, most likely the pedestal, a cylinder here and the arc of the undercut in the paper.

**24 November 2026.** A workstation, 32 threads. `photothermal/run_primo2021_disk.py --level smoke` and
`--level full`. The GaAs disk of Primo et al., [APL Photonics 6, 086101 (2021)](https://doi.org/10.1063/5.0055201) (R = 6
µm, t = 250 nm) on a cylindrical Al₀.₇Ga₀.₃As pedestal (R_ped 0.75 µm, 2 µm tall, T = 0 at its foot, no substrate), with
the constants of their model file, as a wedge of 180°/m between two oblique mirror planes and the plane z = 0
(`geom.disk.pedestal_wedge`; m = 60 at smoke, 61 at full). Full: 344,223 optical and 323,736 thermal unknowns. f_pt is
given with Primo's x_zpf, as g0 on oblique mirror planes is not available.

| | smoke | full | Primo (Zenodo data) |
| --- | --- | --- | --- |
| breathing mode (MHz) | 230.234 | 230.232 | 230.23 |
| m_eff (kg) | 1.091×10⁻¹³ | 1.091×10⁻¹³ | 1.09×10⁻¹³ |
| Im f_pt, total (fN) | 34.20 | 34.09 (+2.5%) | 33.25 |
| Im f_pt, volume part (fN) | −264.8 | −270.7 (−1.2%) | −273.91 |
| Im f_pt, surface part (fN) | 299.0 | 304.8 (−0.8%) | 307.16 |
| τ_1 (µs) | 2.989 | 2.990 (+12%) | 2.676 |
| G_θ,1 (1/(s K)) | 8.785×10¹⁰ | 8.890×10¹⁰ (+3.2%) | 8.614×10¹⁰ |
| R_th,1 (K/W) | 6.449×10⁴ | 6.450×10⁴ (+12%) | 5.759×10⁴ |

- **The convergence over thermal modes** at full, Im f_pt from the first n modes over the direct force: 2.022,
  1.033, 0.975, 0.998, 1.000 and 1.000 for n = 1, 3, 6, 20, 40 and 60. The volume part alone is still 1.026 at 40
  modes, as in the paper. The first mode's force has Im / Re = 4.3×10³, the third's 53 (Fig. 2c: 4×10³, 50).
- **τ_1 and R_th,1 are 12% high together**: the slowest thermal mode is the heat's way down the pedestal, whose outline
  we do not have (only `rUnder` of the model file, BENCHMARK_DATA.md, [Primo et
  al.](../../phofo_sim/benchmarks/BENCHMARK_DATA.md#primo-et-al-apl-photonics-6-086101-2021-doi-10106350055201-with-si-data-zenodo-5076558)).
  The force passes all the same. τ_1 has its own tolerance of 15%.
- **The thermo-optic shift per watt** of all 60 modes is −939 GHz/mW for the standing wave. Primo measured 1695
  GHz/mW on a fabricated R = 5.1 µm disk; context only.
- **The thermo-optic dressing at the disk, 15 December 2026**: with the numbers of their S53 (G_θ R = 2π × 10 GHz/K ×
  4×10⁴ K/W, κ/2π = 10 GHz, κ_abs/2π = 1 GHz, n = 10⁴, Δ = κ/2) and τ_1 = 2.676 µs, |D| = 1.6×10⁻⁴ at 250 MHz; with
  their Table's 1695 GHz/mW, 6.1×10⁻⁴ at 274.184 MHz. Their "≪ 1" holds: the heat cannot follow the vibration, though D
  at Ω = 0 is 0.67 and 2.8.
- **24 November 2026, smoke on the office desktop**: `primo2021_disk_desktop_20261124_1034.txt`, the same.

## Ortiz 2024 crystal

**Result: pass.** In conducting air, as the paper's model is, the largest thermal displacement per kelvin of peak
temperature is −2.2% from Fig. 7a, the optical shift per kelvin +8.2% from Fig. 7b, and the coupling per zero-point
amplitude, \|g0\| / x_zpf, +5.5% from Table I (+6.0% at smoke). g0 itself is 41% above Table I: explained, the
paper's mass counts its half model twice. Smoke and full agree to 0.3% in the slopes, 1e-5 in g0 and 0.5% in
x_zpf.

**21 December 2026, air's constants from the literature.** A workstation, 8 threads, both levels (3 and 23
minutes): passed. The runs below used the air of the paper's software library, as the paper does; `Air()` now takes
air's constants from the literature (CHANGELOG, 21 December 2026), at 293.15 K with k 0.41% higher, c_p 0.07% and ρ
0.05% lower. At full that moves the deformation per kelvin by 1.2e-5 and the optical shift by 1.2e-6 (relative), and
\|g0\| / x_zpf, which does not involve the air, comes back to 1.2e-6. The table below stands in every digit.

**7 December 2026.** A workstation, 32 threads.
The first run of the \|g0\| / x_zpf check with its own solves, and of the benchmark meshing and solving the light once
for air and vacuum ([Faster paths of 7 December 2026](solvers-forms-and-code-review.md#faster-paths-of-7-december-2026)): passed at both levels; every
number of the runs of 24 November comes back in each
printed digit, in air and in vacuum. At full x_zpf is 3.597 fm (smoke 3.58): a ratio taken across the two levels gave
165.5 kHz/fm until then. The silicon crystal of Ortiz et al., [PRA 109, 023504
(2024)](https://doi.org/10.1103/PhysRevA.109.023504), from their `Heat_Transfer.m`: a beam 570 × 220 nm with 7 graded
and 9 mirror cells on each side, clamped at ±8.67 µm, in an air box that conducts heat (2.17 µm at full, 1 µm at smoke);
cubic silicon, (C11, C12, C44) = (166, 64, 80) GPa with [100] along the beam; dn/dT 1.615e-4 1/K from their n_iso(T).
Full: 3.86M optical, 271,189 thermal and 119,884 mechanical unknowns.

| at full | phofo_sim | Ortiz | difference |
| --- | --- | --- | --- |
| optical frequency (THz) | 183.564 | 182.8 (the data; the text says 1570 nm) | +0.42% |
| largest thermal displacement per peak T (pm/K) | 3.777 | 3.861 | −2.2% |
| optical shift per peak T (rad/(s K)) | −4.760×10¹⁰ | −4.40×10¹⁰ | +8.2% |
| \|g0\| / x_zpf of the 3.975 GHz mode (kHz/fm) | 164.7 | 156.1 (4.01 GHz) | +5.5% |
| \|g0\|/2π (kHz): MB, PE | 592.4: 29.6, 562.8 | 420: 23.8, 397 | +41% |
| x_zpf (fm) | 3.597 | 2.69 | ×1.34 |

- **g0.** `Heat_Transfer.m` takes the effective mass as ρ Veff with Veff = 4 ∫\|u\|²/max\|u\|² over its model, which is
  half the beam (extruded to t/2, mirrored in x and y): twice the beam's mass, so its x_zpf, and its g0, are √2 small.
  Ours over Table I's x_zpf is 1.34. Per femtometre, MB is 8.2 against 8.8 kHz/fm (−7%) and PE 156.5 against 147.6
  (+6.0%), both of one sign as in the paper. Its optical normalization uses \|Ex + Ey + Ez\|² for \|E\|²; noted, not
  traced. The sign of g0 changes between smoke and full, as a mode's sign is arbitrary, so the benchmark compares sizes.
- **In vacuum**, beside it: the peak temperature per watt 2.4% higher (2.884×10⁵ against 2.817×10⁵ K/W), the slopes
  the same to 0.3%.
- **The 15.36 MHz mode of Table I** is the in-plane bending of the beam, odd about y = 0: its g0 vanishes by symmetry
  at first order. It is not compared.
- **Their inputs, not the material's defaults.** With silicon's isotropic E = 131 GPa, ν = 0.27 and the polynomial dn/dT
  1.862e-4 (the first run, 24 November) the slope was +25% from Fig. 7b; the deformation passed all the same.
  `Heat_Transfer.m` gives its solid a cubic D matrix, and Fig. 7b's optical solve takes n from the table n_iso(T), whose
  mean slope over the figure's 298.5 to 324.7 K is 1.615e-4; the polynomial only enters their g_TO (BENCHMARK_DATA.md,
  [Ortiz et
  al.](../../phofo_sim/benchmarks/BENCHMARK_DATA.md#ortiz-et-al-phys-rev-a-109-023504-2024-doi-101103physreva109023504-arxiv-240104557-data-zenodo-10477620)).
- **25 November 2026, the geometry from `geom.corrugated_nanobeam`** (office desktop). The
  benchmark now builds the beam with `corrugated_nanobeam.cavity(published("Ortiz2024"))` instead of drawing it itself.
  The smoke model is the same as before: the same drawing (32 holes, 33 pieces, the same area), the same 53 features and
  the same mesh (99,194 elements, 20,208 vertices, the same sum of coordinates). The results above stand. The builder's
  `unit_cell` at smoke, with the benchmark's silicon, as a check that it draws a sensible cell (not compared with
  published bands): the mirror cell's optical gap at X, E_y even about y = 0, is 176.9 to 225.2 THz and holds the 182.8
  THz cavity mode; the defect cell's band edge at X is above it, at 192.3 THz. Mechanically, the mirror cell's fully
  symmetric class has a gap from 3.58 to 4.16 GHz around the 4.01 GHz mode, and over all classes a full gap from 3.58 to
  3.90 GHz (Bands.gaps per class, intersected). The unit cell's benchmark is [Pennec 2011 corrugated
  cell](nanobeams-and-disks.md#pennec-2011-corrugated-cell-band-gaps).
- **The paper's diamond crystal** is in [Burek 2016 diamond crystal](#burek-2016-diamond-crystal).

## Burek 2016 diamond crystal

**Result: pass** against Burek's simulation, at full: the optical mode −0.50%, the flapping mode −1.8% with g0 −3.4% and
x_zpf −1.3%, the swelling mode −1.4% with g0 +8.2% and x_zpf −5.2%. Smoke and full agree to 0.25% in the frequencies,
0.4% in g0 and 1.8% in x_zpf. **Pass** against Ortiz's heating of the same cavity, whose inputs are not all given. Per
kelvin of peak temperature, on a beam that runs on past its last hole as far as their silicon beam does (3.41 mirror
periods, from their `Heat_Transfer.m`), the deformation is 0.6% below theirs at full. The optical shift per unit of
optical frequency is 0.6% above the tangent of their points at 293.15 K. Against the beam clamped half a period after
its last hole, and their straight fit, these were +40% and −15%.

**15 December 2026.** Office desktop, 4 threads; `burek2016.run("smoke")`, 61 s. The
angle-etched diamond crystal of Burek et al., [Optica 3, 1404 (2016)](https://doi.org/10.1364/OPTICA.3.001404), which
Ortiz et al. 2024 heat (their Fig. 7) beside the silicon crystal of [Ortiz 2024 crystal](#ortiz-2024-crystal). Built
by `angled_nanobeam.burek2016()`: a beam of triangular cross-section, 929 nm wide on top and etched at 35° from the
vertical (664 nm high), with elliptical holes straight through; from the defect cell (a, hx, hy) = (464, 327, 289) nm
on the centre hole to the mirror cell (580, 250, 590) nm over 7 cells, quadratic, then 6 mirror cells (Ortiz's Fig.
4a; Burek's Fig. S3a gives a(i)/a_mirror = 0.80 to 0.945, which the quadratic meets to 0.01). One quarter of the beam:
x = 0 and y = 0 are mirror planes, z = 0 is not. Diamond with Burek's (C11, C12, C44) = (1076, 125, 578) GPa and (p11,
p12, p44) = (−0.25, 0.043, −0.172), [110] along the beam as theirs; p rotated as their Eq. S3.

**15 December 2026, full.** A workstation, 32 threads;
`photothermal/run_burek2016_cavity.py --level full`. 2,225,541 optical unknowns (384 s) and 90,118 mechanical;
the optical Q 1.04×10⁵.

| | smoke | full | Burek | full against Burek |
| --- | --- | --- | --- | --- |
| optical mode (THz) | 195.115 (1536.5 nm) | 195.019 (1537.3 nm) | 196 (1529 nm) | −0.50% |
| flapping mode (GHz) | 6.084 | 6.072 | 6.18 | −1.8% |
| its \|g0\|/2π (kHz): MB, PE | 131.5: 50.2, 81.3 | 131.4: 50.3, 81.0 | 136: 62, 74 | −3.4% |
| its x_zpf (fm) | 3.048 | 3.059 | 3.1 | −1.3% |
| swelling mode (GHz) | 8.903 | 8.881 | 9.01 | −1.4% |
| its \|g0\|/2π (kHz): MB, PE | 254.2: 45.1, 209.1 | 253.1: 45.1, 208.0 | 234: 50, 184 | +8.2% |
| its x_zpf (fm) | 2.122 | 2.085 | 2.2 | −5.2% |

- **Each mode** is the one of largest \|g0\| among the 12 solved near Burek's frequency, in the class symmetric about
  x = 0 and y = 0; the next largest near 6 GHz has 13 kHz. MB and PE are of one sign in both modes, as in the paper.
- **Not given by the papers**: the index ([Ruf et al. 2000](https://doi.org/10.1103/PhysRevB.62.16578)'s 2.3875 at 300 K, long-wavelength; dispersion puts 1.5 µm
  about 0.2% higher, which would lower f_o by about as much), the beam's length and ends (clamped half a period after
  the last hole, as Ortiz's Fig. 4a draws it), the holes' axis (vertical). With McSkimin's stiffness (1079, 124, 578)
  GPa, the material's default, the flapping mode is 0.07% higher.
- **The model at smoke** has the light's air over 3 of the 6 mirror cells, 0.5 µm of air and a PML of 2 layers, with
  the beam running on bare to its clamp (`angled_nanobeam.cavity`, `light_mirrors`). With the smoke preset's 3 PML
  layers the optics factorizes in 7.7 GB, with the light's air over the whole beam (0.75 µm) in 10.7 GB: more than
  the office desktop allows. 275,614 optical and 49,485 mechanical unknowns; the optical Q is 2.2e4. Full has 5
  mirror cells and 1 µm of air on the medium mesh: Q 1.04e5 (Burek: 7.4e5, with all 6 mirror cells in the light).
- **17 December 2026: Ortiz's beam and their tangent** (office desktop, 1 thread, a
  lean smoke level under 3 GB: the light over 1 mirror cell, 0.5 µm of air; 24 s). `burek2016.heating_notes` now
  heats a model of its own, `heating_design()`. It is Burek's design clamped 3.41 mirror periods past its last hole
  (1.979 µm, the clamp at 8.981 µm instead of 7.291), as far as Ortiz's silicon beam runs past its last hole in
  `Heat_Transfer.m` (1.70625 µm at a 500 nm period, `ortiz_end_periods`). Their diamond beam's ends are not given;
  Fig. 4a's sketch ends it about half a period after the last hole.

  | lean smoke | phofo_sim | Ortiz | difference |
  | --- | --- | --- | --- |
  | largest thermal displacement (pm/K) | 10.88 | 11.03 (tangent at 293 K: 10.83) | −1.4% |
  | optical shift per unit frequency (1/K) | −2.615×10⁻⁶ | −2.599×10⁻⁶ (tangent at 293.15 K) | +0.6% |
  | optical shift (rad/(s K)), the mode | −3.205×10⁹, 195.124 THz | −3.341×10⁹ (tangent), 204.55 THz | |
  | peak temperature (K/W); mode-weighted / peak | 1.844×10⁴; 0.974 | | |

  - **The deformation is the beam's length.** At smoke, with 0, 0.5, 1 and 2 µm of plain beam added past the clamp,
    it is 15.38, 14.00, 12.81 and 9.90 pm/K, while the shift per unit frequency stays at 2.608 to 2.614e-6 1/K.
    Isotropic stiffness (E 1050 GPa, ν 0.1) changes it by 0.3%. α = 0.72e-6 1/K on the shorter beam would do as well;
    their points are nearly straight (the slope rises 3.5% from 293 to 322 K), so they do not pin α(T) either.
  - **The shift: their n(T) curves.** Fig. 7b's diamond points (Zenodo, 12 points) fit
    f = 204.549951 − 5.317e-4 ΔT − 2.841e-6 ΔT² THz about 293.15 K. Their slope rises 37% from 293 to 328 K, Ruf's
    n(T) 19%. So the straight fit of their text, −3.95e9 rad/(s K) (−3.07e-6 1/K at 204.55 THz), is a mean over that
    range; ours takes one dn/dT, at 293 K. Against their tangent at 293.15 K we are within 0.6%. A straight line
    through their points from 293 to 298 K gives −2.84e-6 (ours −8%). Their diamond n(T) is not stated (their n(T)
    references are silicon's). The ratio to their uniform estimate (0.474) is no longer reported: it set their
    −3.95e9, a mean over 35 K, against a 6.5e-6 1/K that no diamond data at 300 K give.
  - The lean level costs 0.2%: on the shorter beam it gives 15.41 pm/K and −2.609e-6 1/K, smoke 15.38 and −2.608e-6.
  - **Smoke and full** (a workstation, 8 threads, 17 December 2026;
    `photothermal/run_burek2016_cavity.py`, about 15 minutes at full): deformation 10.92 and 10.97 pm/K (−1.0%, −0.6%), shift per
    unit frequency −2.613e-6 and −2.614e-6 1/K (+0.6% both), the mode at 195.112 and 195.025 THz, peak 1.845e4 and
    1.847e4 K/W. The cavity's own comparison passes as before (full: f_o −0.50%, flapping −1.8%, g0 −3.4%, swelling
    −1.4%, g0 +8.2%).

- **The heating, beside Ortiz's Fig. 7, until 16 December** (on the beam clamped half a period after its last hole).
  Diamond as in `materials.Diamond`: k 2100 W/(m K) ([Wei et al. 1993](https://doi.org/10.1103/PhysRevLett.70.3764), Fig. 1), α 1.02e-6 1/K ([Jacobson & Stoupin
  2019](https://doi.org/10.1016/j.diamond.2019.107469) at 293 K), dn/dT = 3.2e-6 n (Ruf 2000). Per kelvin of peak temperature, the beam heated by its optical mode:

  | at full (smoke) | phofo_sim | Ortiz | difference |
  | --- | --- | --- | --- |
  | largest thermal displacement (pm/K) | 15.46 (15.40) | 11.03 | +40% |
  | optical shift (rad/(s K)) | −3.196×10⁹ (−3.197×10⁹) | −3.95×10⁹ | −19% |
  | the same over the optical frequency (1/K) | −2.608×10⁻⁶ (−2.608×10⁻⁶) | −3.073×10⁻⁶ (at 204.55 THz) | −15% |
  | shift over −(ω/n) dn/dT, each with its own dn/dT | 0.815 (0.815) | 0.474 (−3.95 / −8.33) | |

  The peak temperature is 1.71×10⁴ K/W, the mode-weighted temperature 0.97 of it. That is not diamond's conductivity:
  only the diamond conducts, at fixed T at the clamps, so a uniform k scales T without changing its shape; the beam's
  length against the mode sets the 0.97. The ratio in the last row is the filling factor (ε\|E\|², 0.839) times 0.97.
  Theirs, 0.47, is most likely two thermo-optic coefficients, as in their silicon model:
  - Their estimate's −8.33×10⁹ is ω at 1470 nm times (1/n) dn/dT = 6.5e-6 1/K [derived], the value Iodice et al.
    measured on nanocrystalline diamond films ([APL 89, 081906 (2006)](https://doi.org/10.1063/1.2243863)); Ortiz
    cite only silicon papers for dn/dT (refs. 31-33). In silicon their estimate is ω at 1570 nm times 1.72e-4 / 3.48
    (the values of their ref. 32), and their solve takes 1.615e-4 ([Ortiz 2024 crystal](#ortiz-2024-crystal)).
  - Their shift per unit frequency, 3.95×10⁹ / (2π × 204.55 THz) = 3.07e-6 1/K, fits (1/n) dn/dT = 3.8e-6 with our
    filling factor and temperature, or 4.1e-6 if those of their model are 7.7% below ours, as in silicon (0.826 against
    our 0.890). Fontanella et al.'s 4.04e-6 ([Appl. Opt. 16, 2949 (1977)](https://doi.org/10.1364/AO.16.002949); Ruf's
    Table I) is in that range: with it our shift would be 7.1% above theirs per unit frequency, silicon's 7.7%. A
    hypothesis: their diamond inputs are not published.
  - Ruled out: Hz against rad/s, dn/dT against (1/n) dn/dT, a factor 2 from dε = 2n dn, the volume-average T (0.748
    of the peak: the wrong way), and the deformation in their solve (moving boundaries −1.08×10⁹ and photoelasticity
    −0.44×10⁹ rad/(s K) per peak K: also the wrong way). \|E\|² instead of ε\|E\|² gives 0.464, near 0.47, but on
    silicon it would give 0.46 against their 0.83.

  The largest displacement is the beam bowing vertically at its centre (u_z; 23.9 pm/K under a uniform 1 K; u_y at
  most 0.49 pm/K). It is linear in α, and theirs would need α ≈ 0.73e-6 1/K on this beam, but the beam's length, its
  ends and the holes set it as much: on Ortiz's beam length it is theirs (17 December, above). Their Table I repeats
  Burek's couplings times √n̄_cav (n̄_cav = 40 400), and their 5.95 GHz and 1470 nm are not Burek's 6.18 GHz and
  1529 nm: not compared.

## Hauer 2019 claw

**Result: pass.** Heated by 6 µW from 4.2 K, with k and C_p as T³, the arc of the claw reaches 45.2 to 50.7 K (paper
43 to 49 K: +5.2% and +3.5%), and the step response reaches 1 − 1/e in 11.7 ns (9.5 ns: +23%, within its 25%).
Newton's steady state is Kirchhoff's exact transform to 4.5e-6. Full is within 0.1% of smoke. Both differences fit a
path to the bath about 10% shorter in the paper's model, whose anchor is not shown.

**24 November 2026.** A workstation, 32 threads. `photothermal/run_hauer2019_claw.py --level smoke` and
`--level full`. The claw of Hauer et al., [PRA 99, 053803 (2019)](https://doi.org/10.1103/PhysRevA.99.053803), Table I,
with silicon as a boundary-limited phonon gas (c_s 5718 m/s, Λ 218 nm, Eqs. E2 and E3), the anchor at the end face of
l1. Elements of 0.06 µm and order 2 at smoke, 0.03 µm and order 3 at full: 148,141 thermal unknowns, 90 Newton steps
(379 s).

- **Along the arc**, middle to tip: T_f 45.24, 48.43, 50.17 and 50.70 K; τ 12.09, 11.46, 11.62 and 11.74 ns. τ is
  converged in the number of thermal modes (12.08 ns at the middle with 30, 100 or 300).
- **The slowest thermal mode** has τ_1 = 54.6 ns, an effective length π √(c_s Λ τ / 3) of 6.93 µm (Eq. E6; the
  paper: 6.24 µm of l_tot 7.06).

**Rerun 14 December 2026.** The workstation, 8 threads, with the curves held at their data's ends
(`heat_in_time/run_heat_in_time.py --levels full --cases nanoblock blocks claw heat`). T_f and τ at every point as
above, Newton = Kirchhoff to 4.5e-6 (82 s); stepped along the curves against Kirchhoff 2.3e-5 (631 s; 2.32e-5 on 11
December).

## Eichenfield 2009 zipper: heat

**Result: explained.** With its holes and κ = 30 W/(m K), the zipper's R_th is 0.945 of the SI's FEM (heated at
the centre) and its γ_th 1.9 times the SI's. The SI's FEM homogenizes the beams (solid, κ/2): modelled so, R_th is
+5.4% and γ_th +5.8% from it with a mode-sized source (+11% and +12% heated at the centre). The SI's 80 pm
displacement of a 60 K heating is reported, not compared: 175–180 pm with the tension's geometric stiffness, 292–303
pm without; the rest is most likely the clamping, which the SI does not show. 0.06 µm elements change these by
under 1% from 0.12 µm.

**24 November 2026.** A workstation, 32 threads. `photothermal/run_eichenfield2009_thermal.py --size 0.12`
and `--size 0.06` (the office desktop at 0.12 µm:
`eichenfield2009_thermal_desktop_20261124_1019.txt`). The nitride of the [Eichenfield 2009
zipper](zippers.md#eichenfield-2009-zipper) of Eichenfield et al., [Nature 459, 550 (2009)](https://doi.org/10.1038/nature08061),
whose SI gives the FEM compared here; order 2. At 0.06 µm:

| | R_th (K/W) | / SI FEM | γ_th (1/s) | / SI FEM |
| --- | --- | --- | --- | --- |
| the SI's FEM | 1.09×10⁶ | | 5.26×10⁴ | |
| the SI's estimate l / (8 t w κ/2), our l, t, w | 1.154×10⁶ (SI 1.15×10⁶) | 1.059 | | |
| with holes, κ = 30, heated at the centre | 1.030×10⁶ | 0.945 | 9.94×10⁴ | 1.890 |
| with holes, mode-sized source | 9.741×10⁵ | 0.894 | 9.396×10⁴ | 1.786 |
| solid beams, κ_eff = 15, heated at the centre | 1.212×10⁶ | 1.112 | 5.888×10⁴ | 1.119 |
| solid beams, mode-sized source | 1.149×10⁶ | 1.054 | 5.568×10⁴ | 1.058 |

The solid beams are twice as slow as the beams with holes (τ_1 21.3 against 12.7 µs). The displacement uses
`mechanics.release(..., prestress=film)`: the increment on the tensioned film.

## Carmon 2004: bistability and the thermal triangle

**Result: pass.** The steady states of the lumped model (`thermal.thermo_optic.steady_states`) are those of the
paper's Eq. 5 to 1.1e-4, stable as the text says, at the caption's Q = 5×10⁵. The text's triplet at +0.56 Å (0.1,
5.7 and 6.3 K) and the bistable window of Fig. 3a come out at Q = 1.2×10⁵, not the stated 5×10⁵ (within 2.2e-3 and
10%). A laser scan (`thermal.thermo_optic.scan`) jumps at +0.6465 Å, Fig. 1a's 0.64 Å (+1.0%). In time, the scan
follows their Eq. 4 integrated directly to 4.0e-5 of I_h / K, and settles into the cold and warm states at the rates
of Eq. 4 linearized, to 1e-6 and 6e-4.

**25 November 2026.** Office desktop. `carmon2004.run()` (1 s, in the default tests). Carmon, Yang &
Vahala, [Opt. Express 12, 4742 (2004)](https://doi.org/10.1364/OPEX.12.004742): a silica microtoroid, a = ε + dn/dT / n
= 6×10⁻⁶ 1/K, I_h / K = 7.16 °C, τ = C_p / K = 0.398 ms.

| | phofo_sim | paper |
| --- | --- | --- |
| Q 5×10⁵: ΔT of the cold, middle and warm states at +0.56 Å (K) | 0.005456, 5.966, 6.110 | Eq. 5: 0.005456, 5.966, 6.110 |
| Q 1.2×10⁵: the same (K) | 0.0964, 5.687, 6.298 | the text: 0.1, 5.7, 6.3 |
| Q 1.2×10⁵: three states from … to (Å) | 0.2525 to 0.665 | Fig. 3a: 0.23 to 0.625 |
| Q 2×10⁷, an up-scan at 46 Å/s: the jump (Å) | 0.6465 | Fig. 1a: 0.64 |

At the caption's Q = 5×10⁵ the three states span 0.1005 to 0.6635 Å, which neither the text nor Fig. 3a shows.

**15 December 2026: the dynamics.** Office desktop, `carmon2004.run()` (3.5 s, in the default tests). Fig. 1a does not
say where its scan starts, so its times (16, 19 and 32 ms) cannot be compared; the dynamics are compared with their Eq.
4 instead:

| | phofo_sim | Eq. 4 |
| --- | --- | --- |
| Q 2×10⁷, up-scan at 46 Å/s from −0.2 Å: largest \|ΔT − Eq. 4's\| up to its peak, per I_h / K | 4.0×10⁻⁵ | integrated directly in wavelength (Radau, rtol 1e-11) |
| the same: peak ΔT (K) | 6.972 | 6.963, the narrow-line limit (+0.14%) |
| Q 1.2×10⁵ at +0.56 Å, switched on: rate of approach to the cold state (1/τ) | −0.968004 | −0.968005 |
| the same, a slow up-scan stopped there (their Fig. 4a): to the warm state (1/τ) | −6.9050 | −6.9008 |

- **The narrow-line limit.** A resonance can follow a pump moving at v only while heating outruns cooling, I_h / C_p (1
  − ΔT K / I_h) ≥ v / (a λ₀); that ends at ΔT_c = (I_h / K)(1 − v C_p / (I_h a λ₀)) = 6.963 K, where the pump is at
  +0.6454 Å. The finite line lets the peak run 0.0096 K further, about one linewidth of drift.
- **The rates** are d/dΔT of Eq. 4's right side at the state; the middle state's is +5.62/τ: it runs away (their Fig.
  4b). The two Lorentzians, in frequency here and in wavelength in Eq. 4, differ by 1e-5, which moves the states by up
  to 1.5e-4 K; the fit is against the module's own states. Their 1 + D(0) is the dressing of the backaction ("The
  photothermal force and its backaction against exact answers").

## Schneider 2019 beam

**Result: not reproduced.** The SI's R_th of 1.93×10⁶ K/W is about three times what its stated geometry gives:
5.73×10⁵ K/W (0.30) with 18 µm of beam on each side and no air. Its own model (Fig. S3) has the whole 36 µm of beam
on one side of the heated plane, in air. Rebuilt with its constants, that model gives 4.87×10⁵ K/W per watt into the
device (0.25), or 9.74×10⁵ (0.50) with all the power into the half modelled. Along the beam its temperature follows
the colours of Fig. S3 to 0.01 to 0.06, where 18 µm does not (0.04 to 0.11 off). The SI's value is twice even the
higher of these, a factor the SI does not account for. For the device as built (18 µm a side, in air), the model gives
4.16×10⁵ K/W: the SI's value is 4.6 times that, and the paper's κ_abs = 2π × 0.12 GHz, which scales as 1/R_th, would
be 2π × 0.56 GHz. Its Si devices' R_th come from the same model, so the factor of 5 between the GaP and Si κ_abs
should stand. A check of the paper, not a test.

**24 November 2026.** A workstation, 32 threads. `photothermal/run_schneider2019_beam.py --threads 32`
(the office desktop:
`schneider2019_beam_desktop_20261124_1032.txt`, the same). Schneider et al., [Optica 6, 577
(2019)](https://doi.org/10.1364/OPTICA.6.000577), Supplement §4: a GaP beam 542 × 300 nm with 11 holes on each side, no
air.

| | R_th (K/W) | / SI |
| --- | --- | --- |
| the SI | 1.93×10⁶ | |
| 1D, no holes, 18 µm each side | 5.03×10⁵ | 0.26 |
| as stated, 18 µm each side | 5.73×10⁵ | 0.30 |
| 36 µm each side | 1.08×10⁶ | 0.56 |
| 36 µm each side, all the power into one | 2.15×10⁶ | 1.12 |

**What the SI simulated** (Supplement 1, §4, p. 3, Fig. S3 and Table S1; read 17 December 2026):

- Finite elements, the steady state, "only half the structure". Heat flux enters through the cross-section at the centre
  of the beam. The boundaries drawn in blue in Fig. S3 are at 298 K.
- Air at constant pressure around the device, its k, ρ and c_p following the local temperature. No convection, no
  radiation.
- Table S1: k of GaP 110, Si 130 and SiO2 1.38 W/(m K). The beam is 542 × 300 nm with 11 holes a side, and its
  "total freestanding length" is 36 µm (the Si devices are 30 µm).
- The main text (§3B, p. 580) defines R_th by ΔT = R_th P_abs, where P_abs is the absorbed power and the heat flow
  through the device. R_th was not measured.
- Fig. S3: a cylinder of 10 µm radius about the beam, whose wall and far face are at the bath. The lower part is a
  solid at 298 K, its top about 1.2 µm under the beam (the 1.1 µm of buried oxide removed, §3). The beam runs from
  the heated face to the far face. By the figure's own 10 µm arrow along the axis that is about 36 µm, 30 µm by
  where its first dashed line crosses the beam; either way not the 18 µm of half the beam.

**17 December 2026.** Office desktop, 4 threads, with the air model added to
`photothermal/run_schneider2019_beam.py` (`air_model`, `air_resistance`; 2 minutes, output
`schneider2019_beam_desktop_20261217_1035.txt`). The SI's model is rebuilt as a quarter, with mirror planes x = 0 (the
heated face) and y = 0. It has air of 0.0257 W/(m K), the plane at the bath 1.1 µm under the beam, and the cylinder's
wall and far face at the bath. It is order 2, with 0.08 µm elements in the beam and 2 µm in the air (92k and 186k
unknowns, half a minute each). 1 µm elements in the air change R_th by under 0.1%.

| the SI's model, in air | R_th (K/W) | / SI | all the power into the half modelled | / SI |
| --- | --- | --- | --- | --- |
| 18 µm from the heated face (the device) | 4.16×10⁵ | 0.22 | 8.31×10⁵ | 0.43 |
| 36 µm from the heated face (Fig. S3) | 4.87×10⁵ | 0.25 | 9.74×10⁵ | 0.50 |

T / T_max on the beam at 0.55, 0.60, 0.65, 0.70 and 0.75 of the way from the far face, against Fig. S3's colours
(hue read against its colour bar; below 0.3 the bar's dark reds differ in brightness only):

| | 0.55 | 0.60 | 0.65 | 0.70 | 0.75 |
| --- | --- | --- | --- | --- | --- |
| Fig. S3 | 0.30 | 0.35 | 0.41 | 0.47 | 0.55 |
| 36 µm | 0.29 | 0.33 | 0.38 | 0.43 | 0.49 |
| 18 µm | 0.41 | 0.45 | 0.49 | 0.54 | 0.59 |

- **Their model is the 36 µm one**: its profile is Fig. S3's to 0.01 to 0.06. The air bends it as there. A beam
  without air would be straight (about 0.55 at 0.55), and the 18 µm beam is 0.04 to 0.11 above it.
- **The air is not what is missing**: half of air's k gives 6.4×10⁵ K/W (1.28×10⁶ with all the power into the half,
  0.66), with a profile further from Fig. S3's (0.42 at 0.60). Air 3 µm under the beam instead of 1.1 gives
  5.5×10⁵ (0.57).
- **Nor is k**: Table S1's 110 W/(m K) is what is used here. At 298 K no low-temperature κ(T) comes in.
- **What is left**: the SI's 1.93×10⁶ is 1.98 times its own model with all the power through the heated face of the
  half modelled. A doubling for the symmetry, for instance R_th = ΔT / (P / 2) with P already in the half, would give
  it. That is a guess: the SI does not say how its power was counted.

The 1-D fin estimate of earlier (a 10 µm cylinder of air with no plane under the beam) took 20 to 50% off the
no-air values. The FE, with the plane 1.1 µm under the beam, takes 27% off at 18 µm and 55% at 36 µm.

## Silicon conductivity of films and wires

**Result: open.** `experimental/phonon_conductivity.py`, the conductivity summed over phonons with a boundary term for
each, is within the measurements' uncertainty at 17 of 24 points of SOI films from 74 nm to 1.6 µm and from 20 to 300 K;
the gray boundary term of `materials.silicon_conductivity` at 2. The phonon model is too low for the thinnest films at
room temperature (0.66–0.83 of [Ju & Goodson](https://doi.org/10.1063/1.123994)'s 74–246 nm) and for the 0.42 µm layer
at 20–30 K (0.67–0.69); the gray term is too high nearly everywhere, by up to a factor 3. Not used by `Silicon`.

**8 December 2026.** Office desktop, `phonon_conductivity_benchmark.run(model="spectral")` and `model="gray"` (seconds;
`tests/test_phonon_conductivity.py`). The data, read off the papers' figures, and the model's inputs with how each
source was read: BENCHMARK_DATA.md, [Silicon thermal conductivity of films and
wires](../../phofo_sim/benchmarks/BENCHMARK_DATA.md#silicon-thermal-conductivity-of-films-and-wires-8-december-2026).
Tolerances: 20% for Ju & Goodson (their error bars), 25% for [Asheghi et al.](https://doi.org/10.1115/1.2830059) (their
stated uncertainty).

| measured | points | phonon model: within, model / measured | gray term: within, model / measured |
| --- | --- | --- | --- |
| Ju & Goodson 1999, 78–246 nm, 300 K | 6 | 1, 0.66–0.83 | 0, 1.44–1.64 |
| Asheghi 1998, 1.6 µm, 20–302 K | 6 | 6, 0.80–1.10 | 1, 1.08–2.76 |
| Asheghi 1998, 0.83 µm, 25–293 K | 6 | 6, 0.75–1.25 | 0, 1.59–3.23 |
| Asheghi 1998, 0.42 µm, 20–302 K | 6 | 4, 0.67–1.06 | 1, 1.11–2.56 |

- **The model.** [Pop et al.](https://doi.org/10.1063/1.1788838)'s quadratic dispersion (LA, two TA), isotope scattering
  of [Holland](https://doi.org/10.1103/PhysRev.132.2461) as [Mingo](https://doi.org/10.1103/PhysRevB.68.113308) uses it,
  and Mingo's form of the Umklapp rate with B, C and the bulk samples' size fitted to `silicon_bulk_conductivity` from 3
  to 600 K (within 0.81–1.20 of it). A film reduces each phonon's mean free path by Fuchs-Sondheimer, a beam adds v/Λ to
  each rate. The result is corrected by the measured bulk curve (`conductivity`).
- **The free check of the dispersion**, its heat capacity against [Desai](https://doi.org/10.1063/1.555761)'s: 1.015 at
  2 K, 1.23 at 10 K, 1.20 at 30 K, 1.035 at 100 K, 0.98 at 300 K. Its TA branch, fitted along (100) and used in all
  directions, has too many slow phonons from 10 to 50 K.
- **Room temperature.** In the model 38% of the bulk k is carried by mean free paths below 300 nm and 39% above
  1 µm. Ju & Goodson's films need longer ones: their k changes little from 74 to 246 nm. Asheghi's 0.42 µm layer
  at 302 K is 0.97 of the model; the two papers' points at 240 and 420 nm are nearly the same (90–100 W/(m K)).
- **The wire of [Bourgeois et al.](https://doi.org/10.1063/1.2400093)** (130 × 200 nm, 1.3–4 K): measured 5.7–5.9 times
  the model with diffuse walls, the same factor at every temperature (gray: 5.7). The authors put it down to specular
  reflection. A roughness by Asheghi's Eq. (6) does not give a factor independent of T (η = 1.3 nm matches at 2 K and is
  1.7 times too high at 1.5 K and 3 times too low at 4 K), so the wire is reported, not compared.
- **The zipper's beam** (335 × 220 nm, Λ = 304 nm), phonon model against gray term: 0.39 / 0.37 W/(m K) at 10 K,
  12.1 / 23.0 at 30 K, 37.8 / 101.8 at 50 K, 83.5 / 242.6 at 150 K, 61.7 / 136.5 at 295 K. At 30 K the beam is near
  its Casimir limit; the factor of two is the heat capacity of slow phonons that the gray term moves at 5718 m/s.
  Nothing measured on a beam below 50 K and above 4 K was found to tell which is right.
