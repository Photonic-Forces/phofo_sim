# Heat

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

The heat equation on its own: steady, driven and in time, across interfaces, along k(T) and with radiating faces, each
against an exact answer. The scripts are in `photothermal/` and `heat_in_time/`; `heat_in_time/run_heat_in_time.py` runs
the cases at either level.

## Hui 2026 cantilevers and microbridges

**Result: cantilevers pass against the paper's FEM, the bridges are open.** Released from −380 MPa of buried oxide
at the edge the undercut leaves, with nothing in the device layer and nothing fitted, Hui's 12 SOI cantilevers lift
within −1.3 to +3.6% of what their FEM gives, and 3.7 to 11.5% below what they measured, as their FEM is (6 to 11%
below). The one input that matters is the shape of the oxide's edge: a straight edge puts the tips 28 to 42% above
the measurement; the 6.7 µm taper measured in their SEM brings them to 4 to 12% below it. The 14 microbridges, with
the same taper, come out 29% (50 µm) to 46% (170 µm) below the measurement, the mesh converged; the bridges depend on
the taper about twice as much as the cantilevers, and a 3.5 µm taper puts the 50, 120 and 180 µm bridges within −8
to +4%. Bridges and cantilevers ask for different oxide edges (about 3.2 to 3.8 µm of taper against 5.4), so no one
taper fits both, and what their FEM had for the bridges' edge is not known.

**8 December 2026.** Office desktop, 4 threads.
`prestress/run_hui_beams.py`; outputs `hui_beams_cantilevers_across3_desktop_20261208_1234.txt` (the 12 cantilevers),
`hui_beams_cantilevers10,40,65_across2_*_desktop_20261208_13*.txt` (one input at a time),
`hui_beams_bridges50_*_desktop_20261208_1[23]*.txt` (the 50 µm bridge and its inputs). The runs at a taper of 5 µm,
the default before the SEM was measured, are in `results/old/`.

Hui et al., [Microsyst. Nanoeng. 12, 132 (2026)](https://doi.org/10.1038/s41378-026-01277-2) and its Supplementary
Information (BENCHMARK_DATA.md, "Hui et al."): 1.0 µm of silicon on 3.0 µm of thermal oxide (Smart Cut), released in 49%
HF; their model of the wafer's process leaves the oxide at about −380 MPa, the value that fits La Gala's devices ("La
Gala 2022 sliced nanobeams on notches") and Iwase's long beams ("Iwase 2012 beams past buckling"). Supplementary Tables
S1 to S3 give the lifts of 12 cantilevers (10 to 65 µm, 15 µm undercut at the root) and 14 microbridges (50 to 180 µm,
20 µm undercut), five samples each, with their FEM's. The model:

- **cantilever**: half of one cantilever of an array, between the mirrors y = 0 and y = pitch/2 (u_y = 0 on both
  faces: `sym_y` on two parallel planes, which `plane_normal` takes), leaving the straight edge of the bulk; the bulk
  overhangs the oxide by the undercut; the handle below, the outer walls clamped 15 µm beyond the undercut.
- **microbridge**: a quarter of the strip between two slots etched through the device layer (their Fig. 5b), the
  oxide gone within the undercut of the slots (a rounded rectangle, lofted between the oxide's top and bottom).
- **the oxide's edge**: tapered, the undercut given at the oxide's top, 6.7 µm less at its bottom. Their SEM of an
  anchor (Fig. 6b) shows it 16.0 µm wide at the top and 29.4 µm at the bottom, measured in its pixels against the
  10 µm bar (the oxide comes out 3.1 µm thick there, the wafer's 3.0); their Fig. S2 tries 5 and 10 µm.
- **widths**, not stated: read off Fig. 6 in pixels: the bridge's strip 15.6 µm, its slots 6 µm; the cantilevers
  4 µm wide, 20 µm apart (the image gives 3.3 to 6.2 and 17 to 30 µm; both ends tried below).
- cubic silicon, [110] along the beams; the lift is u_z at mid-thickness against the bonded device layer 7.5 µm
  beyond the undercut (their profiles are drawn against the unreleased surface). The cantilevers' release is
  linear (nonlinear changes them by 0.1 nm), the bridges' nonlinear.

| length | tip | measured | their FEM | against measured | against their FEM |
| --- | --- | --- | --- | --- | --- |
| 10 µm | 66.3 nm | 74.9 nm | 67.2 nm | −11.5% | −1.3% |
| 15 µm | 79.0 | 88.3 | 79.4 | −10.5% | −0.4% |
| 20 µm | 91.8 | 103.4 | 91.8 | −11.3% | 0.0% |
| 25 µm | 104.1 | 114.7 | 103.9 | −9.3% | +0.2% |
| 30 µm | 117.4 | 124.9 | 116.0 | −6.0% | +1.2% |
| 35 µm | 130.4 | 136.6 | 127.8 | −4.5% | +2.0% |
| 40 µm | 142.6 | 151.5 | 139.4 | −5.9% | +2.3% |
| 45 µm | 155.8 | 161.9 | 150.4 | −3.7% | +3.6% |
| 50 µm | 169.2 | 177.9 | 166.1 | −4.9% | +1.8% |
| 55 µm | 181.8 | 193.6 | 178.5 | −6.1% | +1.8% |
| 60 µm | 194.6 | 207.8 | 191.3 | −6.3% | +1.7% |
| 65 µm | 206.6 | 225.8 | 203.4 | −8.5% | +1.6% |

Three elements through the device layer (0.5 to 0.9M unknowns, 35 to 96 s each). A line through the tips: 2.56
nm/µm and 40.5 nm at zero length; through the measured ones 2.66 nm/µm and 46.9 nm.

- **Linear in the length, as they find**: the bulk's overhang lifts and turns, and the cantilever carries the turn
  on, nearly straight. Its root lifts 40.2 to 40.6 nm at every length, the edge of the bulk between two
  cantilevers the same.
- **The root against Table S3 (26 nm)**: theirs does not fit their own tips either, which meet zero length at
  47 nm; S3 is most likely measured from another level (Fig. 8e's profile starts some 10 nm above its zero).
- **The mesh**: from two elements through the layer to three the tips move +0.5, −1.9 and −1.1% at 10, 40 and
  65 µm; from one to two, with a 5 µm taper, −2.5 to −4.5% (`results/old/`).

**One input at a time** (two elements through the layer; tips at 10, 40 and 65 µm against the measured):

| | 10 µm | 40 µm | 65 µm |
| --- | --- | --- | --- |
| as above | −11.8% | −4.1% | −7.5% |
| taper 0 (a straight edge) | +27.5% | +41.9% | +35.8% |
| taper 3.5 µm | +6.0% | +14.6% | +11.5% |
| taper 10 µm | −27.5% | −21.9% | −24.6% |
| undercut 12 µm | −21.7% | −9.9% | −10.4% |
| oxide −340 MPa | −21.1% | −14.2% | −17.2% |
| [100] along the beam | −10.1% | −2.0% | −5.5% |
| 6 µm wide, 30 µm apart | −11.9% | −4.3% | −7.4% |
| 3.3 µm wide, 17 µm apart | −11.7% | −3.6% | −7.3% |

- **The taper decides**: from a straight edge to 10 µm it moves the tips by a factor 1.8. Where the oxide pushes
  matters, not only how hard: the further its bottom reaches under the overhang, the less it bends it.
- **The rest is small**: the width and pitch read off the micrograph, within 0.5 points; [100] 2 points up.
- **The lift is linear in the oxide's stress** (−340 MPa gives 0.895 of it): the measurement asks for about
  −410 MPa at the measured taper, or a taper of about 5.4 µm at −380 MPa. Not fitted.

**The 50 µm microbridge** (one element through the layer, 386k unknowns, 7 Newton steps, 117 s): 84.0 nm
(linear 70.2), its ends 55.5 nm, −22.6 MPa left in the strip; measured 118.2, their FEM 117.3: −29%.

| | lift | against measured | σ_xx in the strip |
| --- | --- | --- | --- |
| as above (taper 6.7, undercut 20, strip 15.6, slots 6 µm) | 84.0 nm | −29% | −22.6 MPa |
| taper 0 | 173.8 nm | +47% | −47.1 MPa |
| undercut 25 µm | 95.9 nm | −19% | −20.7 MPa |
| slots 3 µm | 77.1 nm | −35% | −20.6 MPa |
| strip 10 µm | 82.3 nm | −30% | −22.7 MPa |
| [100] along the bridge | 83.5 nm | −29% | −19.2 MPa |

- **The bridges hang on the taper**: a straight edge doubles both the lift and the push in the strip.
- Their wet etch went further for the plates of the SEM (more than 40 µm) than for the bridges (20); whether the
  taper grows with the etch, the paper does not say.

**9 December 2026, a workstation.** 32 threads, the factorization limited to 205 GB
(`prestress/run_hui_beams.py --bridges`): the 14 bridges, the mesh and the taper. One element through the layer:
0.39 to 0.95M unknowns, 2 to 16 minutes a bridge, 5 to 10 Newton steps; every shape stable.

| length | lift | linear | the bridge's end | σ_xx in the strip | measured | their FEM | against measured | against their FEM |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 50 µm | 84.0 nm | 70.2 nm | 55.5 nm | −22.6 MPa | 118.2 nm | 117.3 nm | −28.9% | −28.3% |
| 60 µm | 92.9 | 76.0 | 55.9 | −20.2 | 131.4 | 130.3 | −29.3% | −28.7% |
| 70 µm | 102.4 | 81.8 | 56.4 | −18.1 | 153.9 | 144.1 | −33.5% | −28.9% |
| 80 µm | 108.5 | 84.3 | 54.6 | −16.5 | 168.2 | 163.5 | −35.5% | −33.6% |
| 90 µm | 120.2 | 90.9 | 55.6 | −15.0 | 188.7 | 181.1 | −36.3% | −33.6% |
| 100 µm | 131.5 | 96.0 | 55.5 | −13.9 | 213.9 | 204.4 | −38.5% | −35.7% |
| 110 µm | 142.9 | 101.0 | 55.5 | −12.8 | 242.9 | 228.1 | −41.2% | −37.3% |
| 120 µm | 159.1 | 108.2 | 56.6 | −11.9 | 266.4 | 259.3 | −40.3% | −38.6% |
| 130 µm | 172.8 | 113.1 | 56.6 | −11.1 | 291.8 | 287.3 | −40.8% | −39.9% |
| 140 µm | 187.4 | 117.7 | 56.4 | −10.4 | 321.7 | 322.3 | −41.8% | −41.9% |
| 150 µm | 209.2 | 125.4 | 57.6 | −9.8 | 362.3 | 353.2 | −42.2% | −40.8% |
| 160 µm | 226.4 | 129.7 | 57.2 | −9.2 | 395.5 | 388.1 | −42.7% | −41.7% |
| 170 µm | 244.4 | 133.4 | 56.7 | −8.7 | 450.4 | 421.5 | −45.7% | −42.0% |
| 180 µm | 269.3 | 139.6 | 57.0 | −8.2 | 473.9 | 448.9 | −43.2% | −40.0% |

- **The mesh is not it**: two elements through the layer move the 50 and 120 µm bridges −3.1 and −3.7%
  (1.7M and 3.7M unknowns, 12 and 40 minutes), three −0.6 and −1.4% more (6.9M and 7.2M, 73 and 95 minutes):
  80.9 and 151.1 nm, −31.5 and −43.3% of the measured.
- **The ends lift the same at every length** (55 to 58 nm), and the push left in the strip falls roughly as 1/L (−22.6
  MPa at 50 µm, −8.2 at 180): the oxide shortens the strip by a fixed amount. The nonlinear release adds 20% to the 50
  µm bridge and 93% to the 180 µm one: the long ones are nearing their onset.
- **The gap grows with the length**: theirs rise by 4.0 times from 50 to 180 µm, ours by 3.2.

**The taper on the bridges** (one element through the layer; against the measured):

| taper | 50 µm | 120 µm | 180 µm | lift / linear at 180 µm |
| --- | --- | --- | --- | --- |
| 0 (a straight edge) | +47.0% | +91.6% | +94.1% | 4.1 (past the onset: two load steps, the strip −18.9 → −11.7 MPa) |
| 3.5 µm | −5.0% | −7.6% | +4.1% | 2.9 |
| 6.7 µm (the SEM's; above) | −28.9% | −40.3% | −43.2% | 1.9 |
| 10 µm | −44.7% | −56.9% | −63.0% | 1.6 |

- **A 3.5 µm taper fits the bridges** within −8 to +4% (three elements through the layer would take some 2 to 5%
  off), and their rise with the length too (4.4 times from 50 to 180 µm, theirs 4.0). Interpolating, each bridge
  asks for 3.2 (50 µm) to 3.8 µm (180 µm); the cantilevers asked for 5.4 µm at −380 MPa.
- **So the two kinds disagree** by about 2 µm of taper at the same oxide stress, and the SEM's 6.7 µm fits neither the
  bridges nor, quite, the cantilevers. Their FEM fits both (the bridges within 7%, the cantilevers 6 to 11% below): it
  had an oxide edge, or widths, that the paper does not give. What differs between the two in the wafer: the bridges'
  oxide edge curves round the ends of the slots (a 20 µm radius), the cantilevers' is straight; and their undercuts are
  20 and 15 µm. Not separated here: the oxide's stress and the undercut move the bridges too (25 µm: +14% at 50 µm).
- Not done here: the Raman map of their plate (Fig. 7); the stress-isolation beams; a fit of the taper and the
  oxide's stress to both kinds at once.

## Heat against exact answers

**Result: pass.** The heated bar's static temperature is exact to 1e-14, the driven one to 2.1e-6 and its thermal
times to 3.7e-5 at smoke (full: 3e-9 and 3e-7). The thermal release of a free box, a clamped box and a cooled string
is exact. An optical field heats the bar as its energy density to 2e-4, with the thermo-optic shift to 1e-9. Heat
along a conductivity curve is Kirchhoff's exact solution to 1e-5. A cell periodic along x heats as the exact bar to
1.5e-4 of the peak, static and driven.

**The heated bar** (`benchmarks.heated_bar`): a silicon bar 4 µm long and 0.5 × 0.44 µm across, at T = 0 at both ends
with insulated sides, heated uniformly with q = P / (A L), whose 1D solution is exact in 3D. Static, driven at Ω/2π =
34.55 MHz (a diffusion length of 0.94 µm) and its thermal modes, against T = q (L²/4 − x²) / (2k), the driven cosh
solution and τ_n = ρc_p L² / (k π² (2n + 1)²). Order 3 and 0.25 µm elements at smoke (411 unknowns), order 4 and 0.15 µm
at full (3,200).

| largest difference | smoke | full |
| --- | --- | --- |
| static: R_th and T at three points | 1.1e-14 | 4.0e-14 |
| driven: \|R_th\|, its phase, T at three points | 2.1e-6 | 3.2e-9 |
| thermal times τ_0 … τ_3 (… τ_5 at full) | 3.7e-5 | 2.8e-7 |
| static R_th from the thermal modes / direct | 0.99991 (6 modes) | 0.99996 (8 modes) |

**24 November 2026.** A workstation, 32 threads. `photothermal/run_photothermal_analytic.py --levels
smoke full` (20 s). The same at smoke is in the default tests
(`tests/test_benchmarks.py`), the checks below in `tests/test_thermal.py` (office desktop, default tests).

- **Thermal release**: a free box heated by ΔT expands by α ΔT r with no stress (1e-9); clamped on every face it does
  not move and carries −C : (α ΔT I), the same each way. A cooled string clamped at its ends carries −E α ΔT (+0.3% from
  the clamped ends) and its modes are those of a beam under that tension (1e-3, `stressed_beam`). A release on top of a
  prestress releases only the new strain.
- **Light as the heat source** (`thermal.sources`): the cos² heat of an optical field in the bar gives its exact
  temperature to 2e-4; the thermo-optic shift is −ω (dn/dT / n) times the weighted temperature to 1e-9, and the
  shifts of the thermal modes add up to the static one to 1e-4. Absorbed on the sides only, the same power heats
  the bar within 3% of absorbed in its volume.
- **Constants along their curves** (`thermal.heat`): with k = k₀(1 + βΔT) the clamped bar is Kirchhoff's exact
  solution to 1e-5, in at most 8 Newton steps. The small signal around a heating is the finite difference of two
  heatings to 1e-4. The thermal strain and the index change are ∫ α dT and ∫ dn/dT dT to 1e-6. Without a curve the
  heating is the linear solution to 1e-12.
- **A periodic cell, 15 December 2026** (office desktop, `tests/test_thermal.py`, 0.3 s): a silicon bar cell 0.5 µm
  long, periodic along x, 0.4 × 0.2 µm across, T = 0 on its sides y = ±w/2, heated as 1 + sin(2πx/a). The exact T is a
  parabola across the bar plus sin(2πx/a) times a cosh profile; insulated ends instead of periodic ones would not give
  the sine, whose slope is not zero at x = ±a/2. At order 3 on 177 elements it is exact to 1.4e-4 of the peak static and
  1.5e-4 at Ω = 2×10⁹ rad/s, where the diffusion length is about the half width. On 35 elements at order 3 it is 1.9e-3,
  on 46 at order 2 1.0e-2.

## Heat in time against exact answers

**Result: pass, at smoke and full.** The reduced model (`thermal.reduce`), the inverse Laplace transform
(`thermal.invert`) and the stepper (`thermal.transient`) give the exact temperature in time as the mesh allows: a heated
bar, a half-space under a flux and under a Gaussian pulse, a Gaussian spot, a radiating plate and the strings of
Kanellopulos et al. ([Microsyst. Nanoeng. 11, 28 (2025)](https://doi.org/10.1038/s41378-025-00879-6)), to 3.6e-4 at most
at smoke (the spot) and 9.0e-6 at full (the half-space). Shayduk & Gaal's peak ([J. Appl. Phys. 127, 073101
(2020)](https://doi.org/10.1063/1.5143717), Eq. 16), 2.15 at 0.54 τ, is met to 1.1e-3. Stepped along its T³ curves from
4.2 K, the Hauer claw is Kirchhoff's exact solution to 5.7e-5 (full 2.3e-5).

**What is modelled** (`benchmarks.heat_in_time`, `radiating_plate`, `kanellopulos2025`, `hauer2019.run_transient`;
unknowns at smoke and full):

- **Bar**: the heated bar above, switched on and under a rectangle of τ_0/10, at x = 0 and 1.2 µm, 0.003-3 τ_0, against
  the Fourier series (411, 3,200).
- **Half-space**: a slab 8 µm deep, 0.2 µm square, insulated sides, T = 0 at the far end (1D while √(κt) ≤ 1 µm), under
  a flux (0.1-10 ns) and a Gaussian pulse τ = 1 ns (2,172, 14,854).
- **Spot**: a Gaussian spot d = 1 µm, a pulse τ = 10 ns, at the centre of a quarter box of 8 µm, T = 0 on its far faces
  (19,248, 195,430). Its static response is 0.94 of the half-space's, as the walls at 8 µm should make it; the pulse is
  over before the heat reaches them.
- **Stepped**: the bar's rectangle, the slab's pulse and an insulated bar at 1e-6 per step (full 1e-7); the
  [Hauer 2019 claw](photothermal-forces-and-thermo-optics.md#hauer-2019-claw) heated by 6 µW from 4.2 K at 1e-4 per step, against Kirchhoff's transform
  (8,092, 148,141).
- **Radiating plate**, an eighth, 2 µm thick, ε = 1 at T₀ = 300 K: held at its edges (20 µm, k = 1.24e-4 W/(m K)), its
  slowest mode on tetrahedra and prisms; insulated (4 µm, k = 100) and heated to 300 K, steady and switched on.
- **Kanellopulos 2025**: SiN strings 50 nm thick, 5 µm wide, 10-100 µm long (Fig. 2; T₀ = 300 K, which the paper does
  not give), clamped, a quarter in prisms (`mesh.film.extrude_film`), all faces radiating (5,292-6,372, 54,324-64,728).

| case | against | smoke (order 3) | full (order 4) |
| --- | --- | --- | --- |
| bar, reduced; Laplace | series | reduced 1.3e-5, both within 4.0e-5 | 3.5e-6; 2.0e-7 |
| bar, the reduced model's heat balance | heat absorbed | 3.0e-13 | 4.8e-12 |
| half-space, flux; Gaussian pulse | exact; quadrature | 1.1e-5; 6e-6 | 9.0e-6 (both routes) |
| Gaussian pulse's peak, height; time | quadrature's own, 2.1524 at 0.5409 τ | 2.1e-6; 6.4e-4 (the output grid) | 2.0e-6; 6.4e-4 |
| spot, centre (Laplace after the pulse) | exact integral | 3.6e-4 (2.1e-3) | 1.7e-6 (2.1e-3) |
| stepped bar; insulated bar, heat held / absorbed - 1 | series; heat absorbed | 1.1e-6; 4.4e-14 (1e-6 along Silicon's curve) | 3.6e-8; 3.5e-14 |
| stepped slab, Gaussian pulse | quadrature | 4.9e-6 | 5.1e-6 |
| claw stepped along T³ | Kirchhoff | 5.7e-5 | 2.3e-5 |
| radiating plate's slowest mode, tetrahedra / prisms | exact mode | 3.7e-9 / 9.3e-10 | 3.0e-13 / 3.2e-16 |
| radiating plate, steady: T⁴ balance; profile, tetrahedra / prisms | exact | 2.3e-13; 9.0e-10 / 7.5e-10 | 2.4e-13; 7.5e-10 / 7.5e-10 |
| radiating plate, stepped switch-on | lumped T⁴ | 2.0e-6 | 3.0e-7 |
| strings, τ₁, 10-100 µm | exact mode | 1.3e-11 to 4.7e-10 | 2.0e-10 |
| strings, mean temperature's 1 - 1/e | Eq. 3 (lumped) | 16-17% below | 16% below |

The tolerances (references.toml): at full the bar 3e-5, the balance 1e-9, the slab 1e-4, the radiating plate's mode 1e-8
and its stepping 1e-6, the strings 1e-8; at smoke the strings and the plate's mode 1e-6, the spot 5e-3.

| L (µm) | τ₁ (s) | the mean temperature's 1 - 1/e | Eq. 3 (C/G) |
| --- | --- | --- | --- |
| 10 | 7.0922e-6 | +2.9% on τ₁ | +23.4% on τ₁, +20% on the mean's |
| 20 | 2.8365e-5 | +3.1% | +23.4%, +20% |
| 50 | 1.7713e-4 | +3.1% | +23.3%, +20% |
| 100 | 7.0630e-4 | +3.2% | +23.3%, +19% |

**Smoke, 15 December 2026.** Office desktop, 4 threads, `heat_in_time.run_stepped("smoke")` (11 s):
the stepped rows, at order 3.
**Smoke, 13 December 2026.** Office desktop, 4 threads, after the
[Review of the heat-in-time and nanoparticle code](solvers-forms-and-code-review.md#review-of-the-heat-in-time-and-nanoparticle-code): every case (the
slab's peak, the plate's profile); the rest from 12 December, `heat_in_time/run_heat_in_time.py --levels smoke --cases
bar slab spot radiating strings spheres baffou rod zograf membrane heat`, output
`heat_in_time_levels-smoke_cases-bar..heat_desktop_20261212_1030.txt`.

**Full, 14 December 2026.** A workstation, 16 threads, `--levels full --cases slab radiating mie substrate
baffou zograf membranes rods blocks` (slab's peak, radiating plate); the claw's rerun of that day is under [Hauer 2019 claw](photothermal-forces-and-thermo-optics.md#hauer-2019-claw).
**12 December 2026**, office desktop, 4 threads, `--levels full --cases bar slab`, output
`heat_in_time_levels-full_cases-bar,slab_desktop_20261212_1040.txt` (bar, balance, half-space); the workstation, 8 threads,
with the reduced model's fix, `--cases bar slab spot strings spheres mie substrate` (spot, strings). **11 December 2026**,
the workstation, 16 threads, with the stepper's Cholesky, `--cases stepped radiating strings spheres` (the stepped rows).

Findings, 11-14 December 2026:

- **Order, reduced model.** Every builder solves at the level's order; until 11 December those that build their model
  from a mesh (`heat_in_time`, `kanellopulos2025`, `heat_interfaces.run_spheres`) curved it at the level's order but
  solved at 2, while `heated_bar.run`, `hauer2019`, `thermoelastic_damping` and `run_stack` passed their order and are
  unchanged. The reduced model's space is Gram-Schmidt, twice. Where the bar misses most (1.2 µm, early) the Laplace
  route, exact in time to 1e-10, misses as much: the mesh.
- **The stepper** is Kennedy & Carpenter's ESDIRK3(2)4L[2]SA ([NASA/TM-2016-219173
  (2016)](https://ntrs.nasa.gov/citations/20160005923), §5.1.1) in the enthalpy ∫ ρc_p dT; 1e-3, 1e-4, 1e-5 per step
  give 7.8e-4, 1.1e-4, 1.6e-5 on the linear bar. It factors C + γhK by Cholesky (PARDISO type 2), interfaces included:
  |A x - b|/|b| 1e-14 to 1e-12, where LDLᵀ left 2.6e-5 to 1.3e-2.
- **Curves** (the claw at 4.2 K, [Duh's block](nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz)) are looked up at the quadrature
  points once per state; beyond their data they hold the end constants with a warning. The projected warm start rings
  by 30-45% of a jump; `start="bounded"` keeps the heat (to 1e-16) but spreads the jump (the block's mean at 1 fs 780 K
  of 1200, projected 1147), so projected stays the default.
- **`thermal.heat`'s Newton** (CHANGELOG, 11 December): 71 steps and 16 factorizations on the claw, 9.3 s at smoke and
  83 s at full on a workstation. Against the code before it, back to back on the workstation at 8 threads on 15 December:
  3 s against 18 s at smoke and 61 s against 333 s at full, 71 and 72 Newton steps against 90, and
  every printed number the same. That is both changes of 11 December together, this one and the curves read at the
  quadrature points (next item). On the workstation at smoke 16 threads are twice as
  slow as 4 (54 against 25 s): 8,092 unknowns are too few to share, and the workstation at 4 threads is still slower than the
  office desktop (25 against 15 s).
- **The curves read at the quadrature points** (CHANGELOG, 11 December, **speed**), on the workstation at 16 threads (the same numbers as before): the claw's stepping took 54
  and 41 s at smoke against 116 s, and 526 s at full against 756 s (0.46 against 0.65 s a Newton step); `thermal.heat`
  6.8 s and 57 s against 9.3 s and 83 s. The load was about the same: the reduced solves, unchanged, took 123 s at full
  against 121 s. So 2 to 3 times faster at smoke and 30% at full, less than the office desktop's 5 times at smoke,
  since at full the solves weigh more.
- **τ of the claw**: 11.77 ns stepped at smoke, 11.78 at full, 11.71 / 11.73 from the linear modes: its +24% on the
  paper's 9.5 ns is not the mesh nor the stepping.
- **Radiating faces** (`radiating={boundary: ε}`): `respond`, `modes`, `reduce`, `invert` take h_rad = 4εσT₀³, `heat`
  and `transient` the full T⁴ (linearized, the insulated plate would rise 1,125 K, not 300 K). Piller et al.'s Eq. 4
  ([Appl. Phys. Lett. 117, 034101 (2020)](https://doi.org/10.1063/5.0015166)) is the thin limit: 0.81% short at Biot
  number 0.099, exact at the strings'.
- **Films** in prisms have exact volumes and face areas (`tests/test_mesh.py`) and the residual limit
  `FILM_RESIDUAL_LIMIT` (1e-6, else 1e-8): strings of 1 mm and 10 mm (the exact mode to 2e-7 and 7e-9) stop at
  |A x - b|/|b| = 1-6e-8, condition number near (L/h)² ≈ 10⁹.
- **The strings**: the exact mode adds 2h_rad/(ρc_p w) for the radiating sides. Eq. 3 is lumped (its 8whk/L is
  π²whk/L in the slowest mode); the paper's FEM points (Fig. 2d, only plotted) follow it on a log scale.
- **Unit checks** (`tests/test_thermal_time.py`): pulse responses against quadrature to 1e-9; the Talbot rule
  (Trefethen, Weideman & Schmelzer, [BIT 46, 653 (2006)](https://doi.org/10.1007/s10543-006-0077-9)) to 3e-12. `invert`
  takes each piece of a pulse on its own contour; inside a Gaussian pulse it converges only as 1/N (5% at N = 24) and
  warns.

## Heat across interfaces

**Result: pass.** A sphere heated in a medium and a gold-like nanosphere cooling through G follow the exact Laplace
solution to 9.7e-4 and 1.5e-3 at smoke (the mesh's error, by all three routes) and 1.8e-5 at full. A metal film on glass
under a modulated spot follows Feldman's layered-medium recursion ([High Temp. High Press. 31, 293
(1999)](https://doi.org/10.1068/htrt171)) to 1.2e-4 (full 2.4e-6), through G and through Cahill's 2 nm layer with k = G
d ([Rev. Sci. Instrum. 75, 5119 (2004)](https://doi.org/10.1063/1.1819431), Eqs. 9 and 14-18).

An interface conductance G on a named face between two regions (`interfaces={face: G}` in every thermal solver) lets the
temperature jump there: T is one H1 space per part, joined by ∫ G (T₁ - T₂)(v₁ - v₂) dS (physics/thermal/parts.py).

- **The sphere in a medium**: radius 1 µm, K₁ = 2K₂ and K₁ = K₂/2, perfect contact and through G R/k₂ = 1000, the medium
  to 20 R, elements of R/3 (1,652 unknowns at smoke, 7,689 at full).
- **The nanosphere through G**: R = 10 nm, gold-like in water-like, G = 1e8 and 1e7 W/(m² K) (τ_G 83 ps and 0.83 ns),
  the mean at 0.3, 1, 3, 10 τ_G after a flash (7,924 unknowns at full).
- **The metal on glass**: a quarter 8 µm wide in prisms (`mesh.film.extrude_stack`), T = 0 below 4 µm of glass; 10 and
  30 MHz, by `thermal.respond` (34,249 unknowns at smoke, 518,317 and 535,311 at full).

| case | smoke (order 2) | full (order 3) |
| --- | --- | --- |
| sphere in a medium, perfect contact: steady centre, at 2R, mean; mean switched on at 0.1, 0.3, 1 R²/κ₂ | 7.9e-4, 4.6e-4, 9.1e-4; 9.7e-4 | 1.3e-5 |
| sphere in a medium through G: steady mean; mean switched on | 9.1e-4; 9.7e-4 | 1.3e-5 |
| nanosphere, G = 1e8; G = 1e7 (at 10 τ_G): reduced, Laplace, stepped | 9.2e-4; 1.5e-3 | 9.1e-6; 1.7e-5 (stepped 1.8e-5) |
| metal on glass, through G and through the layer | 1.2e-4 (the centre at 30 MHz) | 2.4e-6 |

The full tolerances (references.toml): the spheres 1e-4, the metal on glass 1e-5. The exact sphere's switched-on values
were themselves off by up to 2.5e-4 until 12 December (repaired: [A gold sphere in water: the
chain](nanoparticles-heated-by-light.md#a-gold-sphere-in-water-the-chain)); the smoke numbers above are after the repair (1.1e-3 before).

**Smoke, 12 December 2026**: the spheres in the smoke run of [Heat in time](#heat-in-time-against-exact-answers).
**11 December 2026**, office desktop, 4 threads: `benchmarks.heat_interfaces.run_stack`, the metal on
glass.

**Full, 12 December 2026.** A workstation, 8 threads, with the reduced model's fix: `--levels full --cases bar slab spot
strings spheres mie substrate`: all
pass. **11 December 2026**, the workstation, 16 threads, with the stepper's Cholesky,
`--levels full --cases stepped radiating strings spheres` (the spheres, 134 s); the
metal on glass in a run of the same day (273 s).

Findings, 11-12 December 2026:

- **The exact sphere** integrates the pulse's response (`Pulse.response`) times Im H along the Laplace solution's one
  branch cut (Gauss-Legendre on 400 pieces of ln u: 1e-10 against 800). For a particle that conducts without limit it
  is Juvé et al.'s Eq. 6 ([PRB 80, 195406 (2009)](https://doi.org/10.1103/PhysRevB.80.195406)) to 7.4e-7 and 9.3e-7
  ([A gold sphere in water: the chain](nanoparticles-heated-by-light.md#a-gold-sphere-in-water-the-chain)).
- **The sphere in a medium**: the error is the mesh's, with or without the interface; G adds 79.65 K/W to the steady
  mean, P/(4πR²G) = 79.58. **The nanosphere**: the exact mean falls to 1/e at 0.127 ns and 0.907 ns; the three routes
  agree to 1e-5.
- **The metal on glass**: the interface and the 2 nm layer differ by 0.4% (6485.9 against 6461.2 K/W at the centre at 10
  MHz) and each meets its own recursion; 1.2e-4 says the 8 µm hold the heat laterally. The benchmark names every edge
  on the mirror lines.
- **The stepper** factors through G by Cholesky ([Heat in time](#heat-in-time-against-exact-answers)). **The reduced
  model** of a sphere in an unbounded medium ran past 200 solves at 1e-6; the benchmark asks for 1e-5.
- **A weak heating along the curves**: `ThermalCurve.lookup` takes the rise, on samples at offsets from the bath, so
  two blocks of Silicon at 30 K stepped to 40 τ reach `thermal.heat`'s steady state to 1.6e-7 at 1 mK and 2e-8 at 0.1
  and 10 K, with the interface and without.
- **Unit checks** (`tests/test_thermal_interfaces.py`): two blocks with G between them, exact to 1e-10; the slowest
  Ritz value the slowest mode to 1e-8; `invert` and `transient` the reduced model to 1e-5.
