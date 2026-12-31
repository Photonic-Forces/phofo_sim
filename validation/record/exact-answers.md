# Exact answers

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Mie sphere

**Result: pass.** The TE₅ multiplet at smoke: f 5.5e-4 and Q −0.77% from the exact Mie root (full: 7e-5, −0.04%),
all 11 modes, also as an octant in all 8 PEC/PMC classes. Q needs a PML with α·d of 1 µm or more; the mesh hardly
matters.

### Mie sphere Q: what sets its error

**9 November 2026.** A workstation. `tests/manual/mie_q_convergence.py` (not included). Each point changes
the full level of the first PML (below) in one or two settings. α·d is the PML strength times its thickness.

| changed from the full level | α·d (µm) | unknowns | error in f | error in Q |
| --- | --- | --- | --- | --- |
| (none) | 0.3 | 294,160 | 9.6e-5 | −2.51% |
| α = 2j | 0.6 | 294,160 | 5.4e-5 | −5.23% |
| α = 4j | 1.2 | 294,160 | 4.7e-5 | +0.08% |
| d = 0.6 µm | 0.6 | 299,468 | 8.1e-5 | +3.13% |
| d = 1.0 µm | 1.0 | 403,192 | 6.7e-5 | −0.04% |
| air and PML elements 0.18 µm | 0.3 | 362,432 | 9.1e-5 | −2.54% |
| air and PML elements 0.12 µm | 0.3 | 519,368 | 8.9e-5 | −2.56% |
| PML elements 0.15 µm | 0.3 | 412,544 | 8.8e-5 | −2.55% |
| PML elements 0.10 µm | 0.3 | 692,444 | 9.0e-5 | −2.56% |
| PML from 1.3 µm | 0.3 | 351,640 | 6.8e-5 | +31.37% |
| α = 2j, PML elements 0.10 µm | 0.6 | 692,444 | 4.8e-5 | −5.17% |
| d = 0.6 µm, PML elements 0.15 µm | 0.6 | 451,020 | 8.1e-5 | +2.91% |
| α = 2j, d = 0.6 µm, PML elements 0.15 µm | 1.2 | 451,020 | 8.0e-5 | −0.21% |
| α = 4j, PML elements 0.10 µm | 1.2 | 692,444 | 4.3e-5 | −0.26% |
| PML from 1.3 µm, α = 4j | 1.2 | 351,640 | 6.9e-5 | +0.46% |
| PML from 1.3 µm, d = 1.0 µm | 1.0 | 463,996 | 8.1e-5 | −0.05% |

- **The mesh hardly matters.** Finer air and PML elements leave Q where it was at every α·d below 1 µm.
- **The PML's strength times thickness does.** With α·d = 0.3 or 0.6 µm the error is −5% to +3%, and +31% when
  the same thin PML starts at 1.3 µm: a wave reflected from the PEC behind the PML returns with a varying phase.
  With α·d of 1.0 µm or more, every point lands within 0.5% of the exact Q.
- **A thick, gentle PML beats a thin, strong one.** 1j over 1.0 µm gives −0.04% and −0.05% wherever it starts;
  4j over 0.3 µm moves between +0.08%, −0.26% and +0.46% with its mesh and its start.
- The reflection is larger than a plane wave's round trip would give. One possible reason: the field of L = 5
  only starts to radiate beyond r = 1.18 µm, so a PML from 1.0 µm starts in its evanescent near field.
- The frequency hardly depends on any of this (5e-5 to 1e-4).
- The cavities' optical PML is 2j over 0.5 µm: α·d = 1.0 µm, at the edge of this range. Checked on the [Chan 2012](https://doi.org/10.1063/1.4747726)
  cavity ("Swept PML layers around a cylinder").

### Mie sphere: the multiplet, the PML and the octant

**6 November 2026.** `benchmarks.mie_sphere`: silicon sphere R = 0.5 µm (ε = 12.10), air to 1.0 µm, radial PML,
PEC outside. TE₅ multiplet (11 modes) against the exact Mie root (222.06 THz, Q = 4669). With the first PML (0.3
µm, α = 1j):

| order | element size in sphere / elsewhere (µm) | unknowns | error in f (mean of 11) | error in Q | spread of the multiplet |
| --- | --- | --- | --- | --- | --- |
| 3 | 0.12 / 0.25 (smoke) | 105,784 | 1.7e-3 | 4.5e-2 | 1.1e-3 |
| 4 | 0.12 / 0.25 | 220,320 | 1.6e-4 | 2.6e-2 | 1.0e-4 |
| 3 | 0.08 / 0.25 (full) | 294,160 | 9.6e-5 | 2.5e-2 | 1.6e-5 |

The frequency converges with refinement in the sphere; Q stayed 2.5% low, from the PML (the section above). Residuals
of all modes ≤ 4e-15.

**The benchmark now** has a PML of 1j over 1.0 µm (`PML_OUTER_RADIUS = 2.0`). Smoke: 248,620 unknowns, f 5.5e-4
(222.180 THz), Q −0.77% (4632), 40 s on 4 threads; tolerances 3e-3 and 2e-2. Full: 403,192 unknowns, Q −0.04%;
tolerance 5e-3. `run_g0` keeps the 0.3 µm PML: it compares no Q.

**As an octant** (6 November; `run_octant`, not included): cut to x, y, z ≥ 0 and solved in all 8
PEC/PMC classes, the 11 modes come out complete: 3 each in PEC PEC PMC, PEC PMC PEC and PMC PEC PEC, 2 in PMC PMC
PMC, none in the other four. Every class with TE₅ modes has an odd number of PMC planes, as inversion requires
for L = 5. Mean frequency error 7.1e-4. The eight classes of an octant are now tested on a metal box
(`tests/test_eigenvalue_modes.py`).

## Elastic box

**Result: pass.** The 12 lowest modes within 1.6e-5 at smoke (order 4) and 1.1e-7 at full; with antisymmetric faces
6.0e-5.

**6 November 2026.** `benchmarks.elastic_box`: silicon box 1.0 × 0.77 × 0.53 µm, crystal axes along the edges,
symmetric ("roller") conditions on all six faces. Exact modes: standing waves, from the Christoffel matrix.
Largest relative error of the 12 lowest frequencies (3.9-7.5 GHz):

| order | element size (µm) | unknowns | largest error |
| --- | --- | --- | --- |
| 3 | 0.2 | 3,636 | 5.6e-4 |
| 4 | 0.2 (smoke) | 8,409 | 1.6e-5 |
| 3 | 0.1 | 27,351 | 8.4e-6 |
| 4 | 0.12 (full) | 45,069 | 1.1e-7 |
| 5 | 0.12 | 87,267 | 5.4e-10 |

- Every computed frequency lies above the exact one, and the errors fall at the expected rate.
- With **antisymmetric** faces (tangential displacement zero), smoke gives 6.0e-5 over the 12 lowest modes
  (4.8-9.3 GHz); tolerance 1e-4. With the crystal turned by 45° the aligned exact modes no longer come out (test).
- This replaces "beam / disk modes", which are exact only in thin-beam or plate approximations.

## Analytic Bloch bands

**Result: pass.** A hollow metal waveguide cell to 2e-3 and a roller channel to 1e-3, order 3.

**6 November 2026.** `tests/test_eigenvalue_bloch.py`, order 3.

- Hollow metal waveguide cell (0.5 × 0.6 × 0.4 µm): the 5 modes between 200 and 520 THz at k = 0.3 π/a, and the
  folded pairs at X, match TE_mn / TM_mn to 2e-3.
- Silicon channel with roller walls: the 8 lowest modes at k = 0.3 π/a match the Christoffel standing waves to
  1e-3.

## Oblique mirror planes and other lattices

**Result: pass.** Mirror planes as constraints give the aligned box's frequencies to 3e-15; a box turned by 30°
converges to 9.5e-7, and the empty hexagonal lattice is right to 4e-6 at M and K.

**6 November 2026.** On a plane that is not normal to x, y or z, a symmetric or antisymmetric mechanical condition
is an exact linear constraint on the unknowns (`physics/mechanics/constraints.py`). The optical PEC and PMC
conditions need nothing new. Periodic faces are paired by translation, so any cell shape and lattice work.

| case | result |
| --- | --- |
| Aligned box, x and y faces as constraints, not Dirichlet conditions, same mesh | the same frequencies to **3e-15**, the same number of unknowns |
| Isotropic box turned by 30° about z, order 4, 0.2 µm, 10 lowest modes | symmetric faces 1.4e-4, antisymmetric 3.1e-4; at 0.14 µm 9.5e-7 (the aligned box at 0.2 µm: 1.3e-5, on more elements) |
| Roller channel turned by 30° about its periodic axis, k = 0.3 π/a, order 3 | 8 modes, 1.0e-3 at 0.12 µm and 8.1e-5 at 0.09 µm |
| Empty hexagonal lattice (a = 1 µm, rhombic cell, PEC on z = 0), order 3 | M: 2 × 173.09 and 2 × 299.79 THz to 4.3e-6. K: the triple 199.86 THz to 3.7e-7 |
| Isotropic hexagonal slab (0.1 µm, roller faces) at M, order 3 | the 10 modes up to 9 GHz to 1.3e-5 |

- The symmetry group the mirrors generate gives `Structure.mass_factor`: 8 for three perpendicular planes, 6 for
  a 60° wedge, 12 for a 30° wedge.
- Cubic silicon is mirror symmetric about the planes along its axes and their 45° diagonals, not at 30° or 60°.
  The mechanics warns about this: a hexagonal structure in a (001) slab cannot be cut at its 60° mirrors for the
  mechanics, except with an isotropic material.

## g0 against exact answers: Mie sphere under a dilation

**Result: pass.** The moving-boundary terms (both forms) and the photoelastic term within 8.4e-4 of exact at smoke
and 4.5e-4 at full, with the right sign, for TE and TM; the PML does not move them.

**11 December 2026.** Office desktop, 4 threads, with the new denominator. The volume
form now divides by xᵀ M x of the eigenproblem ([Complex coupling: the shape
derivative](#complex-coupling-the-shape-derivative-of-the-complex-eigenvalue)): at smoke TE₅ −1.00015 → −1.00039,
TM₅ −0.99986 → −1.00032 (this run's values before the change; the table's are of 9 November), within 3.9e-4 of
exact. The surface form and the photoelastic term do not change. Full level not rerun.

**9 November 2026.** `mie_sphere.run_g0` (`test_mie_g0_overlaps_match_the_exact_dilation`). A dilation u = r of
the sphere shifts every Mie mode by exactly dω/ω = −1 (moving boundary). Its uniform strain changes ε by −ε²(p11
+ 2 p12), and the shift follows from the derivative of the exact Mie root in ε (photoelastic). TE modes have no
normal field at the surface; TM modes test the normal-D term too. Octant, order 3.

| dω/ω per unit dilation | TE₅ smoke | TM₅ smoke | TE₅ full | TM₅ full | exact |
| --- | --- | --- | --- | --- | --- |
| moving boundary, volume form | −1.00022 | −0.99985 | −0.999547 | −0.999868 | −1 |
| moving boundary, surface form | −0.99916 | −0.99934 | −0.999911 | −0.999948 | −1 |
| photoelastic | −0.353906 | −0.345403 | −0.353922 | −0.345414 | −0.353813 (TE), −0.345556 (TM) |

Smoke: 2,528 elements; full: 9,495 elements (a workstation). Every term within 8.4e-4 at smoke and 4.5e-4 at full,
with the right sign. A finer PML mesh changes the TM₅ terms by 1.1e-5 (volume form), 2.4e-4 (surface form) and
7.5e-6 (photoelastic): g0 does not depend on the PML.

**The normal of the moving-boundary term.** phofo_sim has no normal from the geometry in either form. The volume
form (the value used) has no normal at all. The surface form uses the element's own outward normal on every
element face, with Δε = ε_down − ε_up (down the element, up its neighbour), each inner face counted half from
both sides. The normal enters |D_n|² twice but u·n once, so a normal from the wrong side flips g_MB against g_PE:
the group's first implementation paired the integrand
with the software's default normal `nx`; the final one uses `dnx`, the outward normal of the down side.

## Complex coupling: the shape derivative of the complex eigenvalue

**Result: pass.** On leaky optical modes (Q 3 to 31) the volume form of the moving-boundary term is the derivative
of the complex eigenvalue, against a finite difference of the eigenvalue when the mesh moves: to 3e-8 in its real
part and 1.6e-6 of its imaginary part. For that its denominator had to become xᵀ M x of the eigenproblem; with
NGSolve's `Integrate` over the PML it was off by 1.4% to 39% on these modes (changes results, CHANGELOG). The
unconjugated surface form, a different discretization, is within 7.5% of |dω̃/dx| on them, its imaginary part
within 10 to 115%.

**11 December 2026.** Office desktop, 4 threads, with the new denominator.
`tests/manual/test_g0_finite_difference.py`, `tests/test_g0_dissipative.py`. The three-hole beam of the test suite
(`nanobeam.cavity`, smoke, order 2): TE-like optical modes of Q 2 to 31, whose light leaves through the beam into the
PML, and the breathing-class mechanical modes, Q_m 120 to 3800 (a mechanical PML). The mesh moves by ±δ times the
in-phase motion Re(c u) of a mechanical mode continued into the air (`mesh.SetDeformation`), δ = 1e-4 and 5e-5 µm at its
largest; Richardson's extrapolation of the two central differences of the eigenvalue from `optics.solve`. Errors of the
formula against it, relative:

| optical (Q), mechanical | volume, Re (of \|dω̃\|) | volume, Im (of Im) | surface E·E, Re | surface E·E, Im (of Im) | volume before the fix, Re |
| --- | --- | --- | --- | --- | --- |
| 0 (5.2), 1 | 9e-10 | 1.5e-6 | 7.5e-2 | 1.15 | 0.29 |
| 2 (31.3), 1 | 3e-11 | 1.6e-10 | 2.2e-3 | 0.15 | 1.4e-2 |
| 1 (3.5), 3 | 3.4e-8 | 1.6e-7 | 1.4e-4 | 0.10 | 0.39 |

- **The denominator.** The numerator of the volume form matched x^T (dA − λ dM) x, with A and M assembled on the
  mesh moved by ±δ, to 1e-6: the error was all in the denominator. It was `Integrate(ε E·E)` over the whole model
  with the optical PML set, which gave 0.986 − 0.0096i (Q 31) and 1.408 + 0.218i (Q 5) for modes with xᵀ M x = 1.
  NGSolve's `Integrate` does not apply the PML as the assembled matrix does (∫ \|∇V\|² over a PML region came out
  exactly 0), nor does a form applied without its matrix (`nonassemble`: 0.985 + 0.0065i). `Coupling.mass_product`
  now integrates outside the PML and assembles the mass form on the PML elements only: 1 − 2e-16i.
- **What it changes in the real g0.** g_MB moves by about the mode's share in the PML; g_PE and the surface form not at
  all (1e-7). On these modes 1.4% to 42%; on the Mie sphere 4.7e-4 ([the
  dilation](#g0-against-exact-answers-mie-sphere-under-a-dilation)). The cavities with Q ≥ 10⁴ were not rerun: their
  share in the PML is far below that.
- **The flag and the phases.** With `dissipative=True` the real fields of each row are those without it to 1e-12 (the
  threads sum in any order: two calls differ by 4e-15); g̃ does not change when E and u are multiplied by e^{0.7i} and
  e^{−2.1i} (1e-9).
- **The phase ambiguity** of these lossy mechanical modes: after the phase is taken out they are 2.7% to 15%
  imaginary, and the out-of-phase motion changes κ by 0.07 to 3.0 times g_κ (`phase_ambiguity`; 3.0 where g_κ is
  1% of g_ω). g0 warns for 14 of the 16 pairs. The three-hole beam has no phononic shield; a cavity with one has Q_m
  far higher and a smaller ambiguity, not measured yet.

## Complex coupling: exact answers on spheres

**Result: pass.** The complex coupling against exact answers with nonzero dissipative parts, Q 47 to 5100, at full:
Re dω̃/ω̃ of every term within 5e-4 (volume form) and 1.3e-3 (surface form) of exact, per unit motion; dκ/κ of the
volume form within 2.4e-3 on the coated sphere, of the photoelastic term within 8.3e-3. Under the dilation of the
L = 3 modes dκ/κ is off by 2.9e-2 (TM₃) and 5.9e-2 (TE₃) at smoke and full alike: that is the PML's reflection, which
a derivative of κ magnifies, not the mesh (it swings to −6e-2 and −7e-2 when the PML starts 0.25 or 0.5 µm further
out; [what g_κ needs](#complex-coupling-what-g_κ-needs)). The photoelastic term with |E|² over the norm outside the
PML, as g0 had it before, has no dissipative part at all (dκ/κ −0.35 for −4.54 on TM₅).

**11 December 2026, full.** Office desktop, 4 threads, with the sphere checks.
`qnm_g0/run_mie_complex.py --level full`
(`qnm_g0/results/qnm_mie_level-full_desktop_20261211_1042.txt` and `.csv`): the 8 cases, 6,632 to 7,947 elements, 19
to 48 s each. Relative errors of dκ/κ (Re dω̃/ω̃ in the .txt):

| case | Q | MB volume | MB surface | PE |
| --- | --- | --- | --- | --- |
| dilation TM₅ | 9.8e-5 | 3.8e-3 | 1.1e-2 | 2.8e-4 |
| dilation TE₅ | 5.8e-4 | 3.2e-3 | 2.7e-3 | 2.7e-4 |
| dilation TM₃ | 8.1e-4 | 2.9e-2 | 3.0e-2 | 3.1e-3 |
| dilation TE₃ | 2.0e-3 | 5.9e-2 | 5.9e-2 | 8.3e-3 |
| coated TM₅ (outer face, interface; shell, core) | 6.8e-4 | 9.5e-5, 1.1e-4 | 8.2e-3, 5.4e-3 | 1.9e-4, 8.0e-5 |
| coated TE₅ | 8.2e-4 | 2.2e-3, 1.6e-3 | 1.6e-4, 8.8e-4 | 2.8e-4, 9.5e-5 |
| coated TM₃ | 1.1e-4 | 1.2e-4, 3.6e-4 | 1.8e-3, 2.0e-3 | 4.0e-4, 9.1e-5 |
| coated TE₃ | 2.5e-4 | 3.8e-4, 2.4e-3 | 8.9e-5, 2.0e-3 | 7.2e-4, 6.9e-4 |

**14 December 2026, full, rerun.** A workstation, 16 threads, the script as reworked (its tolerances from
`benchmarks/references.toml`, the Mie roots checked), from a copy: the same meshes, every value within 1e-5
(relative) of the run above, 12 to 21 s a case. All 8 pass. On 11 December the script held dκ/κ of the volume form
to its own 5e-2, and so reported TE₃'s dilation (5.9e-2) as failed; it now takes the package's full-level tolerance,
0.1, which the benchmark already had.

The dilation of L = 3 against where the PML starts (smoke; the PML 1.0 µm thick, `AIR_RADIUS` and
`PML_OUTER_RADIUS` changed for the run), dκ/κ of the volume form, exact −1:

| PML from | TE₃ dκ/κ | TE₃ Q (exact 199.15) | TM₃ dκ/κ | TM₃ Q (exact 154.19) |
| --- | --- | --- | --- | --- |
| 1.0 µm | −1.0592 | 198.71 | −1.0291 | 154.23 |
| 1.25 µm | −0.9408 | 198.00 | −0.9926 | 153.93 |
| 1.5 µm | −0.9307 | 199.35 | −0.9745 | 154.17 |

The error swings to both sides of −1 while Q stays within 0.6%: a reflection off the PML that depends on the distance
from the sphere's face, whose derivative is in dκ/κ. The photoelastic term moves by 1% the same way.

**11 December 2026, smoke.** Office desktop, 4 threads, with the sphere checks.
`mie_sphere.run_g0_complex` (the dilation; `test_mie_complex_g0_matches_the_exact_dilation`, marked slow) and
`mie_sphere.run_g0_coated` (the coated sphere; `tests/manual/test_mie_sphere.py`), each case 6 to 12 s. The octant with
the PML of `run`, 1.0 µm thick (that of `run_g0`, 0.3 µm, leaves Q 18% low: with it and the old denominator dκ/κ of the
dilation was −1.58 at smoke). The modes of the class `G0_CLASS` (3 of the multiplet for L = 5, 2 for L = 3), their mean.
dκ/κ with the mode's own κ against the exact one with the exact κ, so the error of Q enters (its error is in the second
column).

The sphere (silicon, R = 0.5 µm) under the dilation u = r: dω̃/ω̃ = −1 exactly, dκ/κ = −1; the photoelastic
term from the derivative of the Mie root in ε (complex: TM₅ −0.345556 + 0.000410i). Relative errors of dκ/κ:

| case (exact Q) | Q | MB volume | MB surface, E·E | PE, E·E |
| --- | --- | --- | --- | --- |
| TM₅ (5115) | 5.5e-3 | 4.0e-3 | 0.11 | 3.8e-5 |
| TE₅ (4669) | 2.2e-3 | 6.3e-3 | 1.4e-2 | 2.9e-4 |
| TM₃ (154) | 2.3e-4 | 2.9e-2 | 4.3e-2 | 3.0e-3 |
| TE₃ (199) | 2.2e-3 | 5.9e-2 | 6.0e-2 | 8.3e-3 |

A coated sphere: a silicon core of radius 0.35 µm in a shell of ε = 2.1 (fused silica's p11, p12) to 0.5 µm, the
exact root of the layered condition (which gives the plain sphere's to 1e-15 with the shell's ε the core's; its
derivative in the core's ε agrees with a finite difference of the FEM eigenvalue to 1e-4). Moving the outer face (u
= r̂ b (r − a)/(b − a) in the shell) or the interface (u = r in the core, r̂ a (b − r)/(b − a) in the shell)
changes the shape, so dω̃/ω̃ is complex: TM₅ −0.032722 − 0.001795i and −0.967278 + 0.001795i (dκ/κ 4.477 and
−5.477). The photoelastic term of each layer under the dilation. Relative errors of dκ/κ:

| case (exact Q) | outer face, volume | outer face, surface | interface, volume | interface, surface | PE shell | PE core |
| --- | --- | --- | --- | --- | --- | --- |
| TM₅ (1256) | 6.3e-5 | 9.7e-3 | 1.2e-4 | 1.2e-2 | 9.9e-4 | 3.3e-4 |
| TE₅ (2798) | 2.5e-3 | 1.7e-4 | 1.9e-3 | 2.1e-3 | 5.7e-4 | 1.9e-4 |
| TM₃ (47) | 5.1e-4 | 2.7e-3 | 1.2e-5 | 5.5e-3 | 2.9e-3 | 9.8e-4 |
| TE₃ (146) | 3.4e-4 | 2.3e-4 | 2.4e-3 | 9.5e-3 | 2.5e-3 | 3.0e-4 |

- **The dilation is the hard case** for the moving boundary: its κ moves least against its frequency (dκ/κ = −1, a
  real shift), so a small imaginary error of dω̃/ω̃ is all of it; 2Q times that error is the error of dκ/κ (Im dω̃/ω̃
  of 1.5e-4 on TE₃). On the coated sphere the same forms are within 2.5e-3. The full run shows what makes the
  dilation's error: the PML (above).
- **NGSolve's `Set` with `definedon` writes every unknown of the field**: a displacement set region after region kept
  only the last region's. The first run of the coated sphere had the core's dilation wiped (∫ \|∇u − I\|² = 0.19 over
  the core), so its photoelastic term was −0.61 for −0.31; the moving-boundary terms passed, as they feel the faces
  only. `mie_sphere._displacement` sets all regions through one MaterialCF.

## Coupling with a dispersive metal

29 December 2026 (office desktop; tests/test_g0_metal.py). The dipole plasmon of a sphere (radius 0.5 µm, ε = -2.6 + 0.1i at
the mode, ω ∂ε/∂ω = 2 (1 - ε) as a Drude metal without loss; the PML 2 µm thick from 1 µm, strength 3j) under a dilation.
The mode follows from k = K(ε) / R with K the root of the Mie resonance condition, and ε follows the frequency, so

d ln k = (-d ln R + a Δε) / (1 - a ω ∂ε/∂ω), a = ∂ ln K / ∂ε,

with Δε = -ε² (p11 + 2 p12) d ln R of the strain (p11 = 0.12, p12 = 0.27, any numbers). No integral of the field enters.

| dω̃/ω̃ | elements, order | moving boundary, volume | moving boundary, surface | photoelastic | dispersion's share |
| --- | --- | --- | --- | --- | --- |
| exact | | −0.17507 − 0.00253i | the same | 0.51104 − 0.02669i | 0.82493 − 0.00253i |
| solved | 963, 3 | −0.17471 − 0.00251i | −0.1662 − 0.0016i | 0.51109 − 0.02661i | 0.82500 − 0.00240i |
| solved | 963, 4 | −0.17505 − 0.00253i | −0.1723 − 0.0024i | 0.51102 − 0.02666i | 0.82488 − 0.00248i |
| solved | 2111, 4 | −0.17506 − 0.00253i | −0.17497 − 0.00253i | 0.51103 − 0.02666i | 0.82490 − 0.00248i |
| before | 2111, 4 | −0.9998 − 0.0003i | +3.69 − 0.63i | 2.91 + 0.26i | 0 |

- **Without the dispersion** the moving boundary is -1 for every sphere: at a fixed ε a dilation scales the mode. How far
  off that is for gold, from the same condition with a Drude ε(ω) (ε∞ 9.5, ħω_p 8.95 eV, ħγ 69 meV) in air: d ln ω / d ln R
  is −0.004, −0.015, −0.057, −0.095 and −0.40 at radii of 10, 20, 40, 60 and 80 nm.
- **Two mistakes** showed up here, both without effect for a positive, real ε. The surface form took 1/ε of the metal as
  1 when seen from its neighbour. The photoelastic term conjugated ε² with the motion, which turned its phase.
- **The conjugated products of the real g0** are not exact for so leaky a mode (Q 2 at the fixed ε): its photoelastic term is
  0.585, its surface form −0.201. For a plasmon take ``dissipative=True``: ``g_omega`` is over the norm of the mode.
- **Not covered**: what strain does to the ε of a metal (`Gold` and `Aluminium` have no photoelastic constants). The mode
  itself was solved with ε at one frequency here; with ε(ω) it is in the next section.

## Modes and spectra with ε(ω)

29 December 2026 (office desktop; tests/test_dispersive.py, and longer runs of the same models). ``optics.solve(...,
dispersive=True)`` and ``driven.solve(..., dispersive=True)`` against the exact sphere, ε following the frequency in both.

**Result: pass.** The dipole plasmon of a Drude sphere (radius 0.5 µm, ε∞ = 1, 3% damping, ε = -2.50 - 0.17i at the mode; an
octant, the PML 2 µm thick from 1 µm, strength 3j) against the root of the Mie resonance condition with ε at the complex
frequency of the root itself, 41.44195 - 1.63788i THz, Q 12.651:

| elements, order | unknowns | f (THz) | Q | error of the complex frequency |
| --- | --- | --- | --- | --- |
| 963, 2 | 9,012 | 41.4124 | 12.877 | 1.0e-3 |
| 963, 3 | 23,496 | 41.4394 | 12.648 | 6.3e-5 |
| 963, 4 | 48,535 | 41.4424 | 12.657 | 2.0e-5 |
| 2484, 3 | 60,880 | 41.4411 | 12.648 | 2.1e-5 |

- **The start hardly matters, within about 5%.** From 0.95, 0.96, 1.04 and 1.05 times the frequency the same mode comes out, to
  1e-7. From 0.93 and 1.08 the first solve, with ε at that frequency, has no plasmon near it: it finds static fields
  only, and says so.
- **Measured data.** A gold sphere of radius 50 nm in ε = 1.777, Johnson & Christy's ε continued to the complex frequency to
  first order, in the solve and in the Mie condition alike: 526.6635 - 56.9902i THz (569 nm, Q 4.62), solved to 3.1e-6
  (92,712 unknowns, order 3). This tests the solve, not the continuation. What the continuation costs is known for a Drude
  metal only, which has ε at both: 0.3% of the frequency at Q 10.9. It goes as 1/Q², so expect 1 to 2% at Q 4.6.
- **The coupling to it.** The shift of the Drude plasmon under a dilation, from the ε of the mode, is that of the exact poles of
  a smaller and a larger sphere within 5e-3.

The spectrum of that gold sphere in water, gold and water each with the ε of its data at each wavelength, against the Mie
series with the same ε (a quarter model, 111,488 unknowns, order 3, one mesh):

| λ (µm) | Q_abs, Mie | error | Q_ext, Mie | error | Q_abs with ε of 0.53 µm throughout |
| --- | --- | --- | --- | --- | --- |
| 0.45 | 2.0611 | −1.7e-5 | 3.1126 | −0.7e-5 | +1.4% |
| 0.50 | 2.2895 | −0.9e-5 | 3.3726 | −0.3e-5 | +5.0% |
| 0.53 | 2.6294 | −1.2e-5 | 4.9784 | −0.7e-5 | the same |
| 0.56 | 2.5685 | +0.9e-5 | 6.7620 | +1.1e-5 | +12% |
| 0.60 | 1.3721 | +6.6e-5 | 5.5436 | +4.0e-5 | 2.3 times |
| 0.70 | 0.1670 | −8.1e-5 | 1.3557 | −5.4e-5 | 22 times |

**Against papers, and a flat face** (`plasmon_modes`; the values and where they were read: BENCHMARK_DATA.md, Part 10):

| case | reference | phofo_sim, full level | difference |
| --- | --- | --- | --- |
| crystal of metal squares, ωa/2πc | 0.23107371 - 0.00014401i (Lalanne 2019, seven codes) | 0.23107193 - 0.00014408i | 7.7e-6; Im 4.8e-4 |
| silver cylinder on 8 nm of polymer on gold, 2πc/ω̃ (µm) | 0.663557 + 0.0146866i (Lalanne 2019, FMM3) | 0.663833 + 0.014736i | 4.2e-4; Im 3.4e-3 |
| its mode volume in the gap (10⁻⁴ µm³) | 0.6390 + 0.0462i (FMM3), 0.6420 + 0.0456i (FEM1) | 0.6381 + 0.0445i | Re 1.4e-3; Im 3.7% |
| gold rod 30 × 100 nm in n = 1.5, 2πc/ω̃ (nm) | 920 + 47i (Sauvan 2013) | 917.6 + 46.9i | 2.6e-3; Im 2.1e-3 |
| its mode volume 10 nm from the end (λ³/10⁴) | 5 - 0.4i | 5.37 - 0.33i | Re 7% |
| a dipole's power there, 870 to 1200 nm, a driven sweep | Fig. 2b, 44 to 417 | 43.6 to 416.5 | within 4.5% |
| gold sphere of radius 100 nm, 2πc/ω̃ (µm) | 0.607 + 0.239i (Sauvan's supplement) | the exact root: 0.60698 + 0.23911i | all digits |
| plasmon of a flat gold face, f (THz) | 759.77640 - 2.135788i (exact) | 759.77653 - 2.135794i | 1.7e-7; Im 3.0e-6 |

- **The rod's 2.4 nm are not explained.** The mode is at 917.9 + 46.9i with more medium and a thicker PML and at 917.7 + 46.9i at
  order 4, so it is not our mesh; the paper gives neither its accuracy nor its resolution. The sweep is off by as much: above
  Fig. 2b on the short side (+4.5% at 870 nm), below it on the long side (-3%), equal at the top (0.1%). At smoke level the
  sweep is within 1.4%, which is partly luck: the coarser mesh has its mode 1 nm higher.
- **Im Ṽ** is -0.33 where the paper prints -0.4: outside its last digit by 0.02.
- **The antenna** (30 December 2026): silver is a Drude metal, gold has a Lorentz term as well (``Drude(lorentz=...)``). The
  elements at the sharp lower rim of the cylinder set Re λ̃: at order 2 it is 0.66479 µm with 2 nm there and 0.66418 with 1
  nm, which extrapolates to 0.66357; at order 3 it is 0.66379 with 0.7 nm. The box and its PML set Im λ̃: 0.014748 with the PML from
  150 nm, 0.014693 (4e-4 off) from 200 nm and 400 nm thick; a larger box at order 2 moves Re λ̃ by 2.5e-4. Im Ṽ stayed 3 to 6%
  low in every run: it takes up the PML's error the most, as `ModeVolume` warns. Ṽ is taken at 45° to the mode, an angle the
  paper shows for its cube and does not print for the cylinder (BENCHMARK_DATA.md); on the mode's axis it is half as large.
- **Sharp corners** set the crystal's error: 5.3e-5 with elements of 0.01a at the corners, 7.7e-6 with 0.003a.

**Where the light of a plasmon goes** (`outcoupling.loss_rates`, 30 December 2026). Its energy now has ε + ω ∂ε/∂ω, and the light
absorbed in each region is a part of κ. The parts add up to κ = 4π |Im f|, which no choice in the split can bring about by itself:

| case | parts over κ | the split, against the exact one |
| --- | --- | --- |
| a standing wave in a Drude medium, ε = 3.34, the field set (order 3) | 1 - 2.3e-4; 1.50 without ω ∂ε/∂ω | absorbed κ/2π 1331.7 GHz, exact 1331.8 |
| plasmon of a Drude sphere of radius 20 nm, Q 39 (order 3) | 1.000 | absorbed 9.47 to 9.56 THz, exact 9.54; radiated 5.55 to 5.47, exact 5.58 |
| the antenna above, full level | 1 + 2.4e-5 | 48% absorbed in the gold, 8% in the silver, 44% leaves; no reference |

The exact split of the sphere is from its Mie poles: κ without damping is what it radiates, the rest of κ what it absorbs. The
two values are for a ramp of 80 and 120 nm. For a mode of low Q the split depends on where the box ends (a 50 nm
sphere, Q 8: 6.2 to 6.7 THz absorbed), since the light on its way out counts as energy; the sum does not.

- **Periodic cells and ports** are checked with a film of a Drude material on silica (R and T of the transfer matrix within
  5e-3 at smoke, order 3) and with a silicon strip (the port's mode as of the model made at that frequency, 1e-9).
- **Several modes.** Five modes of a silicon strip in a metal box, 201 to 277 THz, each settle at silicon's ε at their own
  frequency: solving the model made with that ε gives the same frequency to 1e-6. One ε for all puts them up to 1.2% off.
- **Without** ``dispersive=True`` nothing changes: modes, cross sections, a periodic cell and a port give the numbers of the code
  before it, to 2e-11 or better.
- **A linearized solve was tried and dropped.** With ε's slope in the pencil the plasmon would be found from any start, but the
  modes nearest it were then the metal surface's own, at the scale of the mesh (Q near f/γ, no light in the PML), and the
  plasmon was not among the three asked for.

## Complex coupling: what g_κ needs

**Result: three rules, from the desktop and from 222 runs on a workstation.** Three errors set g_κ, and Q shows none of
them:

1. **The PML's reflection.** The light that reaches the PML's outer wall comes back weakened by R = exp(−A), A = 2 k₀
   Im(α) d. On the Mie sphere it moves dκ/κ by 40 to 130 R at the worst phase, more at larger k₀ (TE₃ 41, L = 7 about
   125), and Q by 3 to 12 R. With the PML of the sphere checks (1j over 1.0 µm, A = 6.5 for TE₃) that is 9% in dκ/κ
   against 0.6% in Q. No mesh refinement changes it; a stronger or thicker PML does. Rule: **A ≥ 12** (R ≤ 6e-6, at most
   8e-4 in dκ/κ). `g0(..., dissipative=True)` warns below it (`PML_ATTENUATION_MIN`, `pml_attenuation`). The default
   PML, 2j over 0.5 µm, has A = 8.1 at 1550 nm; 2j over 0.74 µm reaches 12.
2. **The PML's mesh.** The field in the PML decays over 1/(k₀ Im α), and the PML's elements must follow it. With
   k₀ Im(α) h ≤ 1.5 (h the PML's element size, order 3) every run was at its mesh floor; from 2.4 up dκ/κ was off by
   4e-3 to 0.6. So reach A ≥ 12 by thickness, not strength: at about 2j, with at least A/3 elements across the PML
   (4 at A = 12). TM₇ at 3j and 4j had not reached its floor even with the PML at 0.1 µm (2.7e-3 and 2.6e-2).
   `g0(..., dissipative=True)` warns above 1.5 (`PML_RESOLUTION_MAX`), with `mesh.measurements.pml_resolution`:
   h the mean element size in each PML region (on these meshes within 5% of the size asked for: 0.24, 0.15 and
   0.10 µm for 0.25, 0.15 and 0.1) or a swept layer's height, k in the region's material, the largest over the
   regions. The three-hole beam of the tests warns through its silicon PML region (2.6: layers of 0.1 µm).
3. **At Q of 10⁴ and up, the mesh outside the structure, and order 4 for the surface form.** The volume form
   converges with the air and the PML's mesh (TE₇, Q 1.3·10⁵: 3.4e-2, 9.6e-4 and 8.5e-5 at 0.25, 0.15 and 0.1 µm,
   order 3); order 4 at 0.25 µm does about as well as order 3 at 0.15 µm. κ is made of the radiated field, so g_κ
   needs that field resolved. The surface form at order 3 stays 5% to 18% off on TM₅, TE₇ and TM₇ whatever the mesh
   outside; order 4 takes it under 0.6%.

Q's error is no guide in either direction: on TE₃ with a 0.5j PML Q is 11% off and dκ/κ 160%; on TE₇ at order 3
with the air and PML at 0.1 µm Q is 7.6e-3 off and dκ/κ 8.5e-5. Check on any structure: thicken the PML, refine
outside the structure, and see that g_κ does not move.

**11 December 2026.** Office desktop, 4 threads. `mie_sphere.run_g0_complex` (the
dilation of [the sphere checks](#complex-coupling-exact-answers-on-spheres)) at smoke with `mie_sphere.OctantSettings`
changing one thing at a time; relative errors of dκ/κ (exact −1) of the volume form unless stated.

Where the PML starts, TE₃, PML 1j over 1.0 µm: the error swings with a period of 1.0 µm = π/k₀ (k₀ = 3.24 µm⁻¹),
the round trip to the outer wall; Q's swings with it, 15 times smaller (2 k₀ r_out = 15.6 with r_out = 2.4 µm):

| PML from (µm) | 1.0 | 1.1 | 1.2 | 1.3 | 1.4 | 1.5 | 1.6 | 1.7 | 1.8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Q error | −2.2e-3 | −5.1e-3 | −6.1e-3 | −5.0e-3 | −2.2e-3 | +9.9e-4 | +3.6e-3 | +4.9e-3 | +4.2e-3 |
| dκ/κ error | −5.9e-2 | −1.2e-2 | +3.8e-2 | +7.5e-2 | +8.7e-2 | +6.9e-2 | +2.8e-2 | −2.3e-2 | −6.8e-2 |
| PE dκ/κ error | −8.3e-3 | −1.7e-3 | +5.3e-3 | +1.1e-2 | +1.2e-2 | +9.9e-3 | +4.1e-3 | −3.1e-3 | −9.4e-3 |

The PML's strength, TE₃, PML from 1.4 µm (the worst phase), 1.0 µm thick; and what does not change it:

| PML | A | R | Q error | dκ/κ error | / R |
| --- | --- | --- | --- | --- | --- |
| 0.5j | 3.2 | 3.9e-2 | −2.0e-2 | 1.6 | 41 |
| 0.75j | 4.9 | 7.7e-3 | −7.4e-3 | 3.8e-1 | 49 |
| 1j | 6.5 | 1.5e-3 | −2.2e-3 | 8.7e-2 | 57 |
| 1.25j | 8.1 | 3.0e-4 | −6.7e-4 | 2.0e-2 | 65 |
| 1.5j | 9.7 | 5.9e-5 | −2.5e-4 | 4.2e-3 | 71 |
| 2j | 13.0 | 2.3e-6 | −1.1e-4 | 5.6e-5 | (floor) |
| 1j, 1.5 µm thick | 9.7 | 5.9e-5 | +1.8e-5 | −4.4e-3 | 75 |
| 1j, sphere 0.08 µm / air 0.15 µm / PML 0.15 µm / order 4 | 6.5 | 1.5e-3 | −2.2e-3 | 8.68e-2 to 8.71e-2 | |

TM₃ (A = 7.7 at 1j): 2.9e-2 at 1j, 8.5e-4 at 1.5j, 7e-7 at 2j (from 1.0 µm); 2.8e-2 and 4.6e-4 from 1.4 µm. Its
surface form stays 1.4e-2 off at 2j: that is its mesh (at full: 3e-3).

Past the PML (2j over 1.0 µm, A ≥ 19), L = 5 and 7, the mesh:

| case (Q) | smoke | sphere 0.08 µm | sphere 0.06 µm | order 4 | air and PML 0.15 µm |
| --- | --- | --- | --- | --- | --- |
| TE₅ (4.7·10³) | 7.3e-3 | 4.4e-3 | 4.6e-3 | 2.8e-4 | |
| TM₅ (5.1·10³) | 4.5e-4 | 1.6e-4 | 6.7e-5 | 3.6e-4 | |
| TE₇ (1.3·10⁵) | 3.4e-2 | 2.5e-2 | 3.2e-2 | 7.4e-3 | 9.6e-4 |
| TM₇ (1.6·10⁵) | 6.3e-3 | 1.4e-3 | 2.5e-3 | 1.0e-3 | |

Q's error on TE₇: 1.7e-2, 2.0e-3, 2.3e-3, 1.1e-3 and 1.8e-2 in the same columns; no guide. With the air alone at
0.15 µm 5.4e-3, the PML alone 3.4e-3. The surface form on TE₇ stays 0.1 off (order 3; order 4 on the workstation below).

**11 December 2026, the workstation.** 8 threads,
`qnm_g0/run_pml_reflection.py`: 222 runs (8 of them repeats, which the script has left out since 14 December: 214) in
3.6 h, the longest 31 min (TM₇, order 4, the air and PML at 0.1 µm). Relative errors of dκ/κ of the volume form unless stated;
the runs the parts share came out the same. Rerun on 14 December 2026 (the workstation, 16 threads): the 214 runs in 1.9 h, every error within 3.3e-5 (relative) of these and
the same element counts.

The strength against where the PML starts (1.0 to 1.5 µm, 1.0 µm thick, everything meshed at 0.25 µm, order 3):
the largest error over the six starts, A in brackets, and the error over R at 0.5j:

| case (Q) | 0.5j | 1j | 1.5j | 2j | 3j | dκ/κ / R | Q / R |
| --- | --- | --- | --- | --- | --- | --- | --- |
| TE₃ (199) | 1.6 (3.2) | 8.7e-2 (6.5) | 4.2e-3 (9.7) | 2.5e-4 (13.0) | 3.8e-3 (19.5) | 41 | 2.8 |
| TM₃ (154) | 1.0 (3.9) | 2.9e-2 (7.7) | 8.5e-4 (11.6) | 5.7e-4 (15.5) | 2.8e-3 (23.2) | 48 | 2.6 |
| TE₅ (4.7·10³) | 0.68 (4.7) | 9.9e-3 (9.3) | 1.7e-3 (14.0) | 7.3e-3 (18.6) | 4.5e-2 (27.9) | 71 | 4.4 |
| TM₅ (5.1·10³) | 0.39 (5.3) | 4.0e-3 (10.5) | 1.2e-3 (15.8) | 3.3e-3 (21.1) | 1.2e-2 (31.6) | 76 | 3.8 |
| TE₇ (1.3·10⁵) | 0.31 (6.0) | 2.6e-2 (12.0) | 1.1e-2 (18.0) | 3.4e-2 (24.0) | 0.18 (36.0) | 125 | 12 |
| TM₇ (1.6·10⁵) | 0.17 (6.6) | 1.9e-3 (13.2) | 3.2e-3 (19.8) | 7.0e-3 (26.4) | 9.4e-2 (39.7) | 128 | 10 |

Past A ≈ 12 the error stops falling and climbs again with the strength: the PML's mesh (k₀ Im(α) h at 3j is 2.4 for
TE₃ up to 5.0 for TM₇). It is worst with the PML from 1.0 µm (TE₇ at 3j: 0.18, 6.0e-2 and 6.5e-3 from 1.0, 1.1 and
1.2 µm). For the TE modes that is about where the field turns from near field into radiation, √(L(L+1))/k₀ = 1.07,
1.18 and 1.25 µm for TE₃, TE₅ and TE₇; the TM modes do not follow it.

Strong PMLs against their mesh, from 1.0 µm, the air at 0.25 µm, order 3; k₀ Im(α) h in brackets:

| PML | TE₃, PML at 0.25 µm | 0.15 µm | 0.1 µm | TM₇, PML at 0.25 µm | 0.15 µm | 0.1 µm |
| --- | --- | --- | --- | --- | --- | --- |
| 2j | 1.7e-4 (1.6) | 4.8e-4 (1.0) | 5.3e-4 (0.65) | 6.3e-3 (3.3) | 2.8e-4 (2.0) | 1.5e-4 (1.3) |
| 3j | 3.8e-3 (2.4) | 2.0e-4 (1.5) | 3.3e-4 (1.0) | 9.4e-2 (5.0) | 1.1e-2 (3.0) | 2.7e-3 (2.0) |
| 4j | 1.1e-2 (3.2) | 2.9e-4 (1.9) | 2.9e-4 (1.3) | 0.64 (6.6) | 7.0e-2 (4.0) | 2.6e-2 (2.6) |

Q's error in the same runs: at most 2e-4 on TE₃; on TM₇ 4e-4 to 1.2e-2, and 7.3e-2 at 4j over 0.25 µm.

The mesh outside at high Q, PML 2j from 1.0 µm, the air and the PML meshed alike; volume form / surface form:

| case | order 3, 0.25 µm | 0.15 µm | 0.1 µm | order 4, 0.25 µm | 0.15 µm | 0.1 µm |
| --- | --- | --- | --- | --- | --- | --- |
| TE₅ | 7.3e-3 / 7.2e-4 | 1.3e-3 / 1.4e-2 | 2.5e-4 / 7.5e-3 | 2.8e-4 / 7.0e-4 | 1.8e-4 / 8.5e-4 | 3.1e-5 / 2.2e-4 |
| TM₅ | 4.5e-4 / 0.11 | 9.3e-5 / 0.14 | 1.7e-5 / 5.0e-2 | 3.6e-4 / 1.1e-3 | 5.9e-5 / 6.4e-4 | 9.9e-6 / 2.8e-4 |
| TE₇ | 3.4e-2 / 6.1e-2 | 9.6e-4 / 0.13 | 8.5e-5 / 7.8e-2 | 7.4e-3 / 3.7e-3 | 6.1e-4 / 5.6e-3 | 1.3e-4 / 1.8e-3 |
| TM₇ | 6.3e-3 / 0.17 | 6.9e-4 / 0.16 | 3.4e-5 / 0.18 | 1.0e-3 / 3.8e-3 | 1.6e-4 / 8.5e-4 | 3.2e-5 / 2.2e-3 |

Q's error at 0.1 µm: 9.4e-4, 2.6e-3, 7.6e-3 and 4.6e-3 at order 3 (TE₅, TM₅, TE₇, TM₇); 1.9e-5, 8.9e-5, 1.7e-4
and 9.6e-5 at order 4. On TM₇ the PML's mesh alone made most of the difference (the PML at 0.15 µm with the air at
0.25 µm: 2.8e-4). Re dω̃/ω̃ does not see the PML (TM₇: 7e-6 at every strength), and the photoelastic dκ/κ follows
the moving boundary's, 7 to 14 times smaller. Sizes: order 3 at 0.1 µm is 31k elements (TM₇ 47k) and 3 to 6.5 min;
order 4 at 0.1 µm 14 to 16 min, TM₇ 31 min.

- **Why κ's derivative takes up so much more of the reflection than κ.** On the mesh, dilating the sphere and
  dilating everything outside it the other way is dilating the whole model, which shifts ω̃ by exactly −1 (the PML
  scales with it). So the dilation's error is how ω̃ moves when the PML moves out, which it would not at all without
  the reflection; its phase 2 k₀ r_out moves by 2 k₀ r_out ≈ 15 times the dilation.
- **The sphere benchmark** keeps its PML (1j over 1.0 µm) and its L = 3 dilation errors, now explained.
  `OctantSettings` lets every Mie run take another PML or mesh.
- **Sizes**: a smoke octant is 72k to 145k unknowns at order 3 and up to 3 GB (the sphere run's --check-only left out
  the order and counted 30k: `run_output.print_memory` takes `order` now). A PML meshed at 0.1 µm is 0.6 to 1.1 million
  unknowns and 10 to 21 GB: not for the desktop, not even its --check-only (order 4 with the air at 0.1 µm reached 9 GB
  in the check before it was stopped).

## Complex mode volume and the shift of a small particle

**Result: pass.** `optics.ModeVolume` (Ṽ = N / (ε(r) (E·u)²), N = ∫ ε E·E with the PML, eq 3 of Wu, Gurioli and Lalanne,
[ACS Photonics 8, 1522 (2021)](https://doi.org/10.1021/acsphotonics.1c00336)) against the exact Ṽ of the Mie sphere:
within 3.8e-3 at five points on the z axis, in the sphere and up to 0.4 µm into the air, its phase within 1.1e-3 rad, at
smoke and full for TE₃ (Q 199) and TE₅ (Q 4669). Eq 4, Δω̃ = −ω̃ α / (2Ṽ), against full solves with a small bead beside
or in the sphere: Δω/ω and Δκ/κ within 2.6%, including a bead inside the sphere that narrows the resonance (Q up,
Im(1/Ṽ) < 0 there) where beads in the air broaden it. What is left is the bead's size: it falls as a² with the bead's
radius a (0.55% at a = 20 nm), and the full mesh gives the smoke numbers to 1e-3.

**The exact Ṽ** (`mie_sphere.exact_inverse_volume`). A TE mode is f(r) X_Lm(θ, φ); its norm follows from the
derivative of the exact root in ε, ∫_sphere ε E·E / N = −2 (ε/k) dk/dε (first-order perturbation theory, exact for a
derivative), and ∫_sphere ε E·E = ε ∫₀ᴿ j_L(nkr)² r² dr. On the z axis only the harmonics m = ±1 have a field, so the
sum of 1/Ṽ(z ẑ, ŷ) over the modes of the class (the mesh mixes the degenerate modes; the sum does not depend on how)
is ε(z) f(z)² (2L + 1) / (8π N). The share of N in the sphere is compared mode by mode.

**The beads** (`mie_sphere.run_perturber`). One mesh holds every bead as a region; a bead is absent when its region
has the permittivity around it, so the mesh is the same with and without it, and with it most of the discretization
error. The full solve's shift is the sum over the modes of the class (the trace of the perturbation), against eq 4
summed over the unperturbed modes with Ṽ at the bead's centre and the quasi-static α = 4π a³ (ε − ε_b) / (ε + 2ε_b).
On the octant's z axis a bead stands for two in the full structure (±z). The PML is 2 µm thick (A = 13 at TE₃,
k₀ h = 1.46): κ needs it, as for g_κ.

**15 December 2026, smoke and full.** Office desktop, 4 threads.
`pytest tests/manual/test_mie_sphere.py -k "mode_volume or bead"`; `mie_sphere.run_mode_volume(level, L)`, 3,133
(smoke) and 6,733 (full) elements, 7 to 19 s; `mie_sphere.run_perturber(level)`, 5,774 and 7,924 elements, 70 and
100 s.

1/Ṽ on the z axis, |1/Ṽ ÷ exact − 1| (phase in rad), and the share of N in the sphere:

| case | z = 0.30 | 0.45 | 0.55 | 0.70 | 0.90 µm | share |
| --- | --- | --- | --- | --- | --- | --- |
| exact TE₃ (µm⁻³) | 5.336 − 0.131i | 7.734 − 0.081i | 0.2143 + 0.0038i | 0.0505 + 0.0068i | 0.0133 + 0.0071i | 0.9513 − 0.0144i |
| TE₃ smoke | 2.5e-4 (2e-4) | 5.5e-4 (2e-4) | 1.8e-4 (8e-5) | 2.1e-3 (6e-5) | 3.7e-3 (8e-5) | 1.9e-4 |
| TE₃ full | 2.0e-4 (2e-4) | 3.2e-4 (2e-4) | 6.6e-4 (1e-4) | 9.4e-4 (6e-5) | 3.4e-3 (2e-5) | 1.9e-4 |
| TE₃ full, PML 2 µm (A = 13) | 4.5e-5 (7e-7) | 3.7e-5 (2e-6) | 3.2e-4 (8e-6) | 3.3e-4 (2e-5) | 4.6e-4 (9e-5) | 6.1e-7 |
| exact TE₅ (µm⁻³) | 5.194 − 0.0092i | 14.67 − 0.012i | 0.2320 + 0.00046i | 0.0222 + 0.00064i | 0.00296 + 0.00064i | 0.9745 − 0.0010i |
| TE₅ smoke | 3.1e-4 (7e-5) | 1.5e-3 (7e-6) | 3.7e-4 (6e-5) | 3.8e-3 (3e-4) | 2.5e-3 (1.1e-3) | 3e-5 |
| TE₅ full | 4.0e-4 (4e-7) | 4.9e-4 (7e-7) | 1.1e-3 (3e-6) | 1.1e-4 (3e-6) | 1.1e-4 (7e-5) | 1.8e-6 |

The default octant's PML (1 µm, A = 6.5 at TE₃) is below the rule of `PML_ATTENUATION_MIN`, and `ModeVolume` warns:
TE₃'s norm then carries 1.9e-4 at both levels, and its phases in the sphere 2e-4; with the PML 2 µm thick both drop by
100 to 300. In the air Im(1/Ṽ) is up to 0.53 of Re(1/Ṽ) (TE₃, z = 0.9 µm): the phase of E² that the paper's Fig. 1 maps.
Earlier, at element order 2 (the octant's default, not the benchmark's 3), the same points were off by 1 to 9%.

Re Ṽ against the energy-based V_E (`ModeVolume.energy_volume`, ∫ ε |E|² over the model outside the PML), each mode
of the class at its largest field on the axis, full: TE₅ (Q 4666) within 1.2e-4, Im Ṽ / Re Ṽ 3e-4 to 5e-3 (a mode
each, as the mesh mixed them); TE₃ (Q 199) Re Ṽ 0.5 to 0.6% below V_E, Im/Re up to 5e-2. So for a high-Q mode near
the resonator Re Ṽ is the usual V, as the paper says; for TE₅ 0.095 to 0.36 µm³, 1.6 to 6.2 (λ/n)³ with n of
silicon.

The beads (TE₃, in the class x pmc, y pec, z pec, along y; Δ of the mean ω̃ of the two modes found):

| bead | α (µm³) | Σ 1/Ṽ (µm⁻³) | Δω/ω solved, eq 4 | Δκ/κ solved, eq 4 | error ω, κ |
| --- | --- | --- | --- | --- | --- |
| silicon, a = 40 nm, z = 0.60 µm, in air | 6.33e-4 | 0.1241 + 0.0055i | −8.06e-5, −7.86e-5 | +1.33e-3, +1.32e-3 | 2.6%, 0.97% |
| silicon, a = 40 nm, z = 0.85 µm, in air | 6.33e-4 | 0.0180 + 0.0072i | −1.16e-5, −1.14e-5 | +1.80e-3, +1.79e-3 | 1.0%, 0.42% |
| ε = 20, a = 30 nm, z = 0.35 µm, in silicon | 6.06e-5 | 7.818 − 0.167i | −4.71e-4, −4.74e-4 | −4.40e-3, −4.50e-3 | 0.67%, 2.3% |
| the same, every a = 30 nm (smoke) | | | | | 1.4%, 0.10%; 0.55%, 0.15%; 0.67%, 2.3% |
| the same, every a = 20 nm (smoke) | | | | | 0.55%, 0.33%; 0.20%, 0.002%; 0.28%, 0.81% |

Full gives the smoke numbers to 1e-3. Σ 1/Ṽ at the beads' centres is the exact one to 2e-4 (`results`). The bead in the
sphere sees a field that varies fastest (n k a = 0.34), and its Δκ/κ, a difference of two terms of eq 4, is the last to
converge. Eq 4 is first order in α: the bead's own radiation, −i k³α²/(6π) in 1/α, is second order and left out, as is
the next quasi-static term, of order (ka)². The error falls as a² (a² gives 1.8 and 2.3 for the two steps of the bead at
z = 0.6 µm, the error 1.9 and 2.5; a³ would give 2.4 and 3.4): the field across the bead, not the coupling to the other
modes that eq 4 leaves out, which grows with α ∝ a³ and is what Cognée et al., [Optica 6, 269
(2019)](https://doi.org/10.1364/OPTICA.6.000269), find limits eq 4 for a photonic-crystal cavity.

## Prestressed mechanics against exact answers

**Result: pass.** A released string carries σ (1 − ν) to 0.15% (the clamps), with f within 0.2% and D_Q within 0.45%
of the beam under tension; a cantilever keeps no stress (f to 5e-6); a periodic strip has its stress to 3e-8; a
stress gradient curls a cantilever to +0.3%. Converged at order 2. The stiffened release bends a pulled and a pushed
beam-column as beam theory does, to 0.4% (terms of order (w/L)²), and warns beyond buckling. The nonlinear release
does the same below buckling and bows the beam past it as Euler's post-buckling, to 1.5% at 1.5 times the Euler
stress, with the stress along it back at the Euler stress to 1.3%.

**16 November 2026.** Office desktop, 4 threads. `prestress/run_prestress_checks.py` (under a
minute), output `prestress_desktop_20261116_1702.txt`; the same to the printed digits on a workstation on 20 and 30 November.
`mechanics.release` relaxes the film stress of a material on the released structure; `mechanics.solve(model,
prestress=released)` adds the geometric stiffness of the stress that is left, and gives each mode its dissipation
dilution D_Q = 1 + W_geometric / W_elastic. Silicon nitride as in Fedorov et al., [PRB 99, 054107
(2019)](https://doi.org/10.1103/PhysRevB.99.054107): E = 250 GPa, ν = 0.23, ρ = 3100 kg/m³, film stress 1.1 GPa. The
fast checks are `tests/test_prestress.py` (2.3 s).

**Doubly clamped string**, 10 µm × 200 nm × 100 nm, one octant. Expected: σ (1 − ν) = 847.0 MPa along the string,
nothing across; the odd out-of-plane modes of an Euler-Bernoulli beam under that tension, from its characteristic
equation, with D_Q = 1 / (1 − d ln ω² / d ln σ) of the same beam.

| order | size (µm) | unknowns | σ_xx, middle (MPa) | f, n = 1, 3, 5 (MHz) | against the beam | D_Q | against the beam |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 0.1 (the tests) | 2,186 | 848.42 | 29.3960, 96.0033, 182.394 | +0.034%, −0.020%, −0.19% | 7.477, 3.569, 2.197 | −0.31%, +0.08%, +0.40% |
| 3 | 0.1 | 6,284 | 848.29 | 29.3889, 95.9758, 182.322 | +0.016%, −0.043%, −0.22% | 7.478, 3.570, 2.198 | −0.29%, +0.12%, +0.45% |
| 4 | 0.1 | 13,661 | 848.26 | 29.3873, 95.9708, 182.312 | +0.013%, −0.047%, −0.23% | 7.478, 3.571, 2.198 | −0.28%, +0.13%, +0.45% |
| 3 | 0.05 | 23,558 | 848.27 | 29.3886, 95.9754, 182.322 | +0.017%, −0.043%, −0.22% | 7.478, 3.570, 2.198 | −0.28%, +0.12%, +0.45% |

- σ_xx is 0.15% above σ (1 − ν), the other components below 1e-5 Pa: the clamps hold the string's ends at the film's
  width. Converged at order 2: what is left grows with the mode number and is the solid against the beam model.
- **The closed form D_Q = 1 / (2λ + π² n² λ²) is not a check at this size**: it is the limit of small λ; at λ = 0.050
  it is off by −7.7%, +13% and +55% for n = 1, 3, 5, where the exact beam agrees to 0.5%.

**Cantilever**, 5 µm, order 3. It loses all its stress (2e-4 Pa left), so its modes must be those without: 5.80744,
36.32929 and 101.43494 MHz without stress, the same to 5e-6 with the released stress (D_Q = 0.99999), and 32.86,
104.06 and 190.26 MHz with the film stress itself, not released: the geometric stiffness must use the released stress.

**The strip as a periodic cell**, period 1 µm, order 2: the release with a periodic u_s, and `bloch.solve(...,
prestress=released)` against ρ ω² = σ k² + (E h² / 12) k⁴. σ_xx = 847.000024 MPa (the release holds the sliding cell
with a mass term of 1e-8 of the stiffness, `HOLD`, which is the 3e-8).

| k (µm⁻¹) | k h | f (MHz) | beam under tension | difference | string alone |
| --- | --- | --- | --- | --- | --- |
| 0.25 | 0.025 | 20.9572 | 20.9572 | −0.000% | 20.80 |
| 1 | 0.1 | 92.8342 | 92.8612 | −0.029% | 83.19 |
| 2 | 0.2 | 233.674 | 234.351 | −0.29% | 166.38 |
| π | 0.31 | 478.982 | 483.866 | −1.0% | 261.36 |

The difference grows with k h, downwards: the beam model has no shear and no rotary inertia.

**Cantilever with a stress gradient**, σ(z) = γ z, γ = 2 GPa/µm, order 3. Expected curvature γ (1 − ν) / E: u_z =
19.370 nm at mid-length and 77.253 nm at the tip, for 19.250 and 77.000 nm (+0.6%, +0.3%: the clamp holds the first
part flat across).

**A model with a mechanical PML**: the three-hole silicon beam of the test suite at −39 MPa ([Iwase 2012](https://doi.org/10.1088/0960-1317/22/6/065028)'s SOI stress).
The release treats the PML's solid as ordinary silicon clamped behind it (mean σ_xx −21.4 MPa in the beam). The GHz
modes shift by 6e-5 to 6e-4, their Q by under 2%, D_Q = 0.999 to 1.000. Saved and reloaded (`ps.save`, `ps.load`), the
release is solved again on the reloaded model; the modes' residuals are 3e-13.

**Stiffened release: a beam-column** (30 November 2026, office desktop; `tests/test_prestress.py`,
3 s). `release(model, stiffen=True)` solves the release again with the geometric stiffness of the stress the last pass
left, until it settles. A clamped beam 20 × 0.4 × 0.2 µm (E = 160 GPa, ν = 0.22), order 2, half of it, with a film
stress σ0 along it (N = σ0 w t) and a temperature T = G y (x² − L²/4), an eigen-curvature whose load is uniform.
Expected: the centre deflection of EI w'''' − N w'' = q, clamped, w(0) = q L² / (8N) · (1 − tanh(kL/4) / (kL/4)), k² =
N / EI (tan for compression).

| | kL | w stiffened / w linear | beam-column | linear against EI w'''' = q | stiffened against the beam-column | passes |
| --- | --- | --- | --- | --- | --- | --- |
| pulled, σ0 = 341 MPa | 8 | 0.3869 | 0.3885 | −0.21% | −0.62% | 3 |
| pushed, σ0 = −85 MPa (0.41 of Euler's load) | 4 | 1.6777 | 1.6722 | −0.21% | +0.12% | 3 |
| pushed beyond Euler's load, 1.1 × | 6.91 | the wrong way | | | warns: buckles | 3 |

- The ratio is off by −0.42% and +0.33%, and by −0.09% and +0.07% at twice the length (same kL): an effect of order
  (w/L)² that the beam model leaves out, not of the release.
- **T = G y x²**, the same load in beam theory, bent the 3D beam 1.12% further: that temperature is largest at the
  clamps, where the clamped face adds a stress the beam does not have. Zero at the clamps, it is gone.
- Beyond buckling the fixed point is the unstable equilibrium, bent the wrong way; the release checks for it with one
  mode solve near zero and warns. A structure whose supports give way (the zipper oxide release, a separate script, not
  included) takes more than two passes.

**Nonlinear release: the beam-column past buckling** (30 November 2026, office desktop;
`tests/test_prestress.py`, 4 s and 15 s). `release(model, nonlinear=True)` minimizes the Saint Venant-Kirchhoff energy
by Newton's method. The same beam, clamped Euler stress σ_cr = π² E w² / (3 L²) = 210.6 MPa, started from a 4 nm bow.
Expected: the centre bows by a = (2L/π) √((|σ0| − σ_cr)/E), and the stress along the axis falls back to −σ_cr.

| | w(0), nonlinear | expected | σ_xx on the axis at x = 2.5 µm | stable |
| --- | --- | --- | --- | --- |
| pushed, kL = 4, with T = G y (x² − L²/4) | beam-column's to +0.1% | | | yes |
| 1.2 σ_cr | 0.2136 + 0.004 µm | 0.2066 µm (+5.3%) | −206.2 MPa (−2.1%) | yes |
| 1.5 σ_cr | 0.3274 + 0.004 µm | 0.3266 µm (+1.5%) | −207.8 MPa (−1.3%) | yes |

- Below buckling the nonlinear release is the stiffened one, to eight digits. The 4 nm seed's weight falls off as the
  load passes σ_cr further. The lowest eigenvalues of the tangent are positive: the bow is a minimum.
- **Speed.** The tangent assembles in 0.2 s for 17,761 unknowns (14 s as the plain difference of energies). Since 1
  December the release starts just past the onset along the buckling mode, continues by arc length and
  reuses factorizations while Newton converges fast: 1.5 σ_cr in 26 Newton steps and 12 s, for 116 at first, the same
  shape to the printed digits; the 100 µm Iwase beam 197 s for 840 on the desktop (on a workstation 336 s for 761 s), the
  zipper on its oxide 6 minutes for 11, its shape the same to 1e-13.

**Not done here.** A film that curls by more than about its thickness is the nonlinear release's to check. Films too
thin for tetrahedra (20 nm thick, millimetres long) need other elements. Published devices: "Unterreithmeier 2010
strings" and the zippers.

## Thin films against exact answers

**Result: pass.** At order 3 the ribbon is within +0.1% in f and −0.2% in D_Q of the beam, the clamped plate within
1e-4, the square membrane +0.02% in f and −0.7% in D_Q (the formula's own error). The dilution needs elements of a
boundary layer at the clamp.

**17 November 2026.** Office desktop, 4 threads with the film model. `film/run_film_checks.py`
(under a minute), output `film_desktop_20261117_0937.txt` (on a workstation on 20 November: the same). `mechanics.film` (`phofo_sim.physics.mechanics.film`) models a film
too thin for solid elements as a plate in the plane of its outline: `film.release` relaxes the film stress in plane
stress, `film.solve` finds the out-of-plane modes of the Kirchhoff plate with the geometric stiffness of that
stress, their dilution D_Q = 1 + W_geometric / W_bending and their effective mass. The bending term is discretised
with the C0 interior penalty method on H1 elements. The fast ones of these checks are `tests/test_film.py` (4 s).

**Ribbon**: the 10 µm × 200 nm × 100 nm string of the prestress checks, as a film (a quarter), released from
1.1 GPa. Expected: σ (1 − ν) = 847.0 MPa along it, and the modes and dilution of the Euler-Bernoulli beam under the
stress found.

| order | size (µm) | penalty α | unknowns | σ_xx, middle (MPa) | f, n = 1, 3, 5 (MHz) | against the beam | D_Q | against the beam |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 0.2 | 8 | 156 | 848.52 | 29.4696, 96.6252, 185.7822 | +0.280%, +0.623%, +1.662% | 7.451, 3.491, 2.112 | −0.67%, −2.11%, −3.46% |
| 3 (the default) | 0.2 | 8 | 312 | 848.52 | 29.4164, 96.1350, 182.9959 | +0.098%, +0.113%, +0.138% | 7.481, 3.559, 2.184 | −0.26%, −0.21%, −0.17% |
| 4 | 0.2 | 8 | 520 | 848.52 | 29.4129, 96.1224, 182.9687 | +0.087%, +0.100%, +0.123% | 7.483, 3.560, 2.185 | −0.23%, −0.18%, −0.16% |
| 3 | 0.1, 0.05 at the clamp | 8 | 609 | 848.40 | 29.4124, 96.1223, 182.9718 | +0.091%, +0.105%, +0.128% | 7.482, 3.560, 2.184 | −0.24%, −0.19%, −0.16% |
| 3 | 0.2 | 4 | 312 | 848.52 | 29.4150, 96.1299, 182.9853 | +0.094%, +0.108%, +0.132% | 7.482, 3.560, 2.185 | −0.25%, −0.20%, −0.17% |
| 3 | 0.2 | 32 | 312 | 848.52 | 29.4188, 96.1436, 183.0137 | +0.107%, +0.122%, +0.147% | 7.479, 3.559, 2.184 | −0.29%, −0.23%, −0.19% |

- **Order 3 is converged to 1e-4**; order 2 is not (its bending moment is constant in each element). The penalty
  does not matter between 4 and 32 (1e-4).
- What is left against the beam, +0.1% in f and −0.2% in D_Q, is the plate: across its width a ribbon two
  thicknesses wide is a little stiffer in bending than a beam. The same string as a solid (order 3) gave +0.02%,
  −0.04%, −0.2% in f and −0.3%, +0.1%, +0.45% in D_Q against the same beam: film and solid agree to 0.1% in f for
  the first mode and 0.4% for the fifth, where the solid's shear shows.
- The released stress is 848.4 to 848.5 MPa in the middle, as in the solid (848.3): the clamps.
- **Rerun on 30 November 2026** with the release geometrically nonlinear, the default since
  (`film_desktop_20261130_1540.txt`; on a workstation, the same): the ribbon's
  stress 848.54 for 848.52 MPa (848.43 for 848.40), its frequencies 1e-5 higher, every difference against the beam the
  same to the digits above. The plate and the membrane, which are not released, are unchanged.

**Clamped circular plate**, radius 5 µm, 100 nm thick, no stress, a quarter with a curved edge. Exact:
f = λ² / (2π a²) √(D / ρh) with λ² = 10.2158, 34.877 and 39.771 for the three lowest modes that are even in x and y.

| order | size (µm) | unknowns | difference |
| --- | --- | --- | --- |
| 3 | 1.0 | 174 | +9e-5, +2.6e-3, +2.5e-3 |
| 3 | 0.5 | 798 | +3e-6, +1.0e-4, +1.0e-4 |
| 4 | 0.5 | 1,416 | +2e-6, +1e-6, +4e-6 |
| 3 | 0.25 | 3,204 | +3e-6, +6e-6, +9e-6 |

**Clamped square membrane**, side 60 µm, 50 nm thick, 1 GPa in x and y given as a uniform stress, a quarter. With λ =
(h/a) √(E / 3σ(1 − ν²)) = 0.0078: f_11 = √(σ/ρ) / (√2 a) · (1 + λ) and D_Q = 1 / (λ + π² λ² / 2) = 123.2 (Yu, Purdy and
Regal, [PRL 108, 083603 (2012)](https://doi.org/10.1103/PhysRevLett.108.083603)). The film bends within 0.235 µm of the
clamped edge (`Plate.boundary_layer`), and the dilution needs elements of that size there:

| element size at the clamp | elements | f (MHz) | against (1 + λ) | D_Q | against Yu 2012 |
| --- | --- | --- | --- | --- | --- |
| 4 boundary layers | 334 | 6.7512 | +0.080% | 134.64 | +9.3% |
| 2 | 708 | 6.7478 | +0.029% | 124.71 | +1.2% |
| 1 | 1,519 | 6.7474 | +0.023% | 122.64 | −0.4% |
| 0.5 (the default of `film.from_face`) | 2,924 | 6.7473 | +0.021% | 122.28 | −0.7% |
| 0.25 | 5,613 | 6.7473 | +0.021% | 122.25 | −0.8% |

- The frequency does not need the fine edge (0.06% from coarsest to finest); the dilution does: 9% too high with
  elements of four boundary layers. At the default it is converged to 3e-4.
- The 0.8% left against the formula is the formula's: it is the first two orders in λ.
- The effective mass of the 1,1 mode is a quarter of the film's mass, to 2% (the test).

**Not done here.** A film that wrinkles; a stress that varies through the thickness; where a mode bends sharply away
from a clamp (a tether meeting a pad) the caller still has to refine the mesh.

## Driven responses: a dipole in free space, and the Mie sphere decomposed

**Result: pass.** The dipole's power within 1.6e-4 of exact (full: 2.0e-4). AAA on the driven Mie sphere finds the
three TE₅ poles 9e-11 from the eigenvalues (full: 3.5e-9) and the coefficients on the modes to 6e-12. At full the
mode shapes have their own tolerance, set by how close the multiplet's modes lie.

**17 November 2026.** Office desktop, 4 threads with `driven` and `modal`.
`tests/manual/test_mie_sphere.py -k "dipole or driven"` (36 s): `mie_sphere.run_dipole` and `mie_sphere.run_driven`,
smoke, order 3, one octant of the sphere's model with the 1.0 µm radial PML of "Mie sphere".

`driven.solve` solves (A - λM) x = b with the forms of the eigenproblems and a source: a current element (a
Gaussian current of moment I·l and width w) for the optics. `modal.project` gives the response's coefficients on
eigenmodes; `modal.aaa` fits a rational function in λ to the response sampled at the driven frequencies
(set-valued AAA, through 16 random projections of the whole field), and reads its poles and residues. Both rest on
an identity of the discrete problem: the matrices are complex symmetric and the modes are normalized to x_nᵀ M x_n =
1, so x = Σ_n x_n (x_nᵀ b) / (λ_n - λ), with a_n = x_nᵀ M x = x_nᵀ b / (λ_n - λ) for each mode on its own
(phofo_sim/solve/modal).

**A dipole in free space** (air in place of silicon, the current element at the centre along z, w = 50 nm, in the
class x PMC, y PMC, z PEC; 76,080 unknowns). The power it gives the field, -½ Re ∫ J*·E, against the exact Z0 k²
|I·l|² / 12π · exp(-k² w²):

| f (THz) | phofo_sim (W) | exact (W) | difference |
| --- | --- | --- | --- |
| 200 | 1.68012×10⁻¹⁰ | 1.68036×10⁻¹⁰ | −1.4×10⁻⁴ |
| 300 | 3.57823×10⁻¹⁰ | 3.57880×10⁻¹⁰ | −1.6×10⁻⁴ |
| 400 | 5.89123×10⁻¹⁰ | 5.89157×10⁻¹⁰ | −5.7×10⁻⁵ |

The source's units and sign (exp(-iωt)) are right, and the PML takes what is radiated. Elements of 0.08 µm in the
inner ball instead of 0.12 move it by under 2×10⁻⁴.

**The Mie sphere across TE₅** (the class x PMC, y PEC, z PEC holds 3 of the 11 modes of the multiplet, split by
1.2×10⁻⁵; 72,404 unknowns). A current element inside the sphere, at 13 frequencies within 4 linewidths of the exact
resonance; no eigensolve enters AAA:

| | AAA of the driven response | against |
| --- | --- | --- |
| poles found | 3, one per mode of the multiplet | the eigensolve |
| mean frequency, Q | 222.0927 THz, 4658 | exact Mie: +1.5×10⁻⁴, −0.22% |
| poles against the eigenvalues | 8.8×10⁻¹¹ (largest \|Δλ\| / \|λ\|) | the eigensolve, same discrete problem |
| mode shapes against the eigenmodes | 7.4×10⁻¹² (1 - \|x̃ᵀ M x\|) | the eigensolve |
| coefficients on the 3 eigenmodes | x_nᵀ b / (λ_n - λ) to 5.9×10⁻¹² | the identity |

- **AAA resolves modes closer than the linewidth**: the three poles are 1.2×10⁻⁵ apart, a fortieth of the
  linewidth, and each is found to 10⁻¹⁰ from 13 samples and 6 support points (fit error 1.3×10⁻⁸).
- **The difference to the exact root is the mesh's**: the same as the eigensolve's on this mesh, as it must be.
- **At the resonance the response is the three modes**: 3.4×10⁻⁵ of its energy lies outside them.
- In `tests/test_driven.py`, the same on a closed metal box (a pole inside the samples to 1.3×10⁻⁷ from 16 samples,
  no power at a real frequency) and on the breathing mode of a short nanobeam with a mechanical PML.

**20 November 2026, full level.** A workstation, 32 threads. `driven/run_driven_benchmarks.py
--level full`; smoke again, the same as the desktop's but in the digits at the solvers' accuracy
(the identity 5.6×10⁻¹² for 5.9×10⁻¹²). Elements of 0.08 µm in the inner ball for
0.12.

- **The dipole**: within 2.0×10⁻⁴ of the exact power (120,596 unknowns).
- **The Mie sphere** (115,524 unknowns): AAA's mean f +1.7×10⁻⁵ and Q −0.04% from the exact root, as the eigensolve
  on this mesh; poles 3.5×10⁻⁹ from the eigenvalues; coefficients on the eigenmodes to 5.7×10⁻¹⁰ (1.5×10⁻¹¹ for the
  same run on the desktop, 4 threads: the solver's accuracy).
- **The mode shapes failed their tolerance: 7.5×10⁻⁷ for 1×10⁻⁷. The cause is the multiplet, not the solvers.** The
  finer mesh splits the three modes less: the closest two are a 190th of the linewidth apart, against a 38th at
  smoke. A pole's error Δλ mixes the shapes of two modes split by Δ by about Δλ / Δ, here 1.6×10⁻³, and 1 - |x̃ᵀ M
  x| is half its square. Measured on the desktop (20 November, the same run): a mixing of 1.9×10⁻³ into the nearer
  mode, and 7.4×10⁻⁷. The pole of the pair is also the less exact one (3.5×10⁻⁹; the third mode 3.5×10⁻¹⁰).
- So the mode shapes now have their own tolerance, `aaa_mode_shape_abs_tol`, 1e-7 at smoke and 1e-5 at full, and
  the report gives the splitting in linewidths. Both levels pass with it on the desktop, with the same numbers.

## Ports: a straight waveguide, and the Chan 2012 cavity's transmission

**Result: pass.** A straight waveguide transmits to 3e-4 at smoke and 1.4e-6 at full. The [Chan
2012](https://doi.org/10.1063/1.4747726) cavity's transmission has the eigenmode's pole (Q to 2e-10) and coupled-mode
theory's peak (7e-4), at smoke and full, with 1 and 2 mirror holes. The mirrored guide's phase, 7e-3 rad at smoke and
full, is the guide's own mesh error at order 2: at order 3 on the same mesh it is 1.0e-4 (15 December).

**17 November 2026.** Office desktop, 4 threads with `driven.ports` and `nanobeam.in_line`.
`tests/manual/test_transmission.py`: `transmission.run_straight` (160 s) and `transmission.run_cavity` (480 s, 7 GB),
smoke, order 2.

**How a port works** (phofo_sim/solve/driven/ports.py). A port is a short slab of the waveguide cut out of the model,
its two faces identified as periodic, so that the mesh is the same on both. A Bloch-periodic space on the slab alone
gives the guided mode on the model's own elements, at the β where its frequency is the driving one (secant method).
It is an exact eigenvector of the discrete waveguide there, so the rest is exact at the discrete level:
- **Launch**: with χ = 1 on the unknowns beyond a cut across the slab, b = ±[A - λM, χ] E_in (discrete total field /
  scattered field) launches E_in with amplitude 1 into the model and nothing the other way.
- **Measure**: K(w, u) = wᵀ [A - λM, χ] u is the discrete Lorentz reciprocity form; it does not depend on the cut,
  vanishes for two modes travelling the same way, and gives the amplitude of each mode on any cut. -Im(ūᵀ [A - λM,
  χ] u) is the power through the cut, so each port mode is scaled to unit power.
- **Mirror**: a device symmetric about x = 0 is solved as an octant with one port, in the class where the port
  mode's transverse field is even (PMC) and odd (PEC): S11 = (r_e + r_o) / 2, S21 = (r_e - r_o) / 2.
- **The slab's length** must keep β·length away from a multiple of π, where its Bloch phases for the two directions
  are nearly the same (at 0.67 µm, β·length = 6.5, the backward band folded back lay 7 THz from the forward one and
  the search took it). The default is 2.5π for a guess of β, 0.79 µm here; the search warns near a multiple of π.

**A straight waveguide** (the Chan 2012 beam without holes, 529 × 220 nm silicon, 1.5 µm between the ports and each
end PML; n_eff 2.321, 2.410, 2.504 at 185, 194, 205 THz):

| | quarter, two ports | octant, two classes |
| --- | --- | --- |
| free DOF | 165,171 | 84,732 |
| \|T - 1\|, largest | 3.0×10⁻⁴ | 5.8×10⁻⁶ |
| R, largest | 6.0×10⁻⁶ | 5.0×10⁻⁶ |
| phase of S21 against βL (rad) | 3.6×10⁻³ | 7.0×10⁻³ |
| power the launch sends back | 4×10⁻¹¹ | |

What is left is the mesh's: the wave meets a mesh outside the slabs whose guided mode differs slightly from the
slabs' exact one.

**The Chan 2012 cavity between two waveguides** (its taper and 1 mirror hole on each side, `total_holes` 9;
octant, 330,165 free DOF). Its fundamental mode in this model, PEC class of x = 0: 193.513915 THz, Q 69,550. The
two classes at 13 frequencies within 3 linewidths, AAA fitted to the measured amplitudes (6 support points, error
3.8×10⁻¹¹):

| | from the transmission | against |
| --- | --- | --- |
| pole: frequency, Q | 193.513915 THz, 69,550 | the eigenmode: 0 and 9×10⁻¹¹ |
| peak transmission | 0.9740 | coupled-mode theory (2Γ_e / Γ)² = 0.9734, Γ_e from AAA's residue |
| width at half maximum | 2.7796 GHz | f0 / Q = 2.7824 GHz (−1.0×10⁻³: one step of the grid it is read from) |
| R at the peak | 1.9×10⁻⁵ | a lossless mirror's (Q/Q_rad)² = 1.7×10⁻⁴: not one (below) |
| coefficients on the eigenmode | x_nᵀ b / (λ_n - λ) to 7×10⁻¹¹ | the identity |
| AAA of the field: pole, mode shape | 9×10⁻¹⁶, 4×10⁻¹⁶ | the eigenmode |

- **Q_e = 1.41×10⁵ per port, Q_rad = 5.2×10⁶** (from 1/Q = 1/Q_rad + 2/Q_e). With 2 and 3 mirror holes the
  eigenmode's Q is 2.1×10⁵ and 6.3×10⁵: about 3 times per hole, the coupling to the waveguides.
- **The mirror loses light off resonance too**: 3 linewidths away T + R = 0.971 (0.026 and 0.945). The first
  hole, where the waveguide ends abruptly, scatters about 3% into radiation; the straight guide loses under 3×10⁻⁴.
  With that loss in the direct path, single-mode coupled-mode theory with a lossless mirror does not fix the
  reflection at the peak (1.7×10⁻⁴ for the 1.9×10⁻⁵ measured). The pole, the peak from the residue and the width
  do not depend on it. Q_rad is a small difference of two rates (1/Q - 2/Q_e), known to about 10%.
- **At its resonance the field is the cavity mode**: 1.8×10⁻⁴ of its energy lies outside it.
- So the transmission is the eigenmode's, coupled to two ports: the driven benchmark, waveguide transmission
  decomposed onto cavity modes.

**20 November 2026, full level** (the medium preset). A workstation, 32 threads.
`driven/run_driven_benchmarks.py --level full`; the cavity with 2
mirror holes (`--only cavity --mirror-holes 2`). Smoke again: the same as the desktop's but at the solvers' accuracy (the pole's Q
1.9×10⁻¹⁰ from the eigenmode's, for 9×10⁻¹¹).

The straight waveguide (10 minutes):

| | quarter, two ports | octant, two classes |
| --- | --- | --- |
| free DOF | 734,205 | 292,248 |
| \|T - 1\|, largest | 1.4×10⁻⁶ (smoke 3.0×10⁻⁴) | 1.3×10⁻⁴ (smoke 5.8×10⁻⁶) |
| R, largest | 1.4×10⁻⁷ | 2.2×10⁻⁷ |
| phase of S21 against βL (rad) | 7.9×10⁻⁴ (smoke 3.6×10⁻³) | 7.0×10⁻³ (smoke 7.0×10⁻³) |
| power the launch sends back | 5×10⁻¹³ | |

- **The two-port guide converges with the mesh**; its error is the mesh's, as said above.
- **The octant's phase is the mesh's, 15 December 2026** (explained). The octant was 7.0e-3 rad at smoke and full while
  the quarter converged, and its |T - 1| grew from 5.8e-6 to 1.3e-4. Office desktop, 4 threads, smoke, the straight
  guide (scripts not kept in the repo): the port sits at exactly half the quarter's L (0.75 µm), so no reference plane
  is off. Each class alone is off in |r| by equal and opposite amounts (+9.4e-4 and -9.4e-4 at 194 THz): the guide's
  small real reflection, S11 about 2e-3, split between the classes; it cancels in S21. The phase grows with β (6.0, 6.4,
  7.0e-3 rad at 185, 194, 205 THz) and changes sign with the guide's length (-2.3e-3 for a guide of 2.5 µm; the quarter
  goes from 2.4e-3 to 6.2e-3): a phase gathered along the guide outside the slabs, as in the quarter. At order 3 on the
  same smoke mesh it is 1.0e-4 to 1.7e-4 (1.5 µm) and -6e-5 to -1.2e-4 (2.5 µm), and |T - 1| at most 6.5e-6: the method
  converges. The medium mesh refines the octant's silicon less than the quarter's (mean edge 81 nm against 68; 2.5
  against 3.5 times the smoke elements), and at order 2 the error is not monotone in the mesh, so the same 7.0e-3 at
  both levels was a coincidence. Within the tolerances (1e-3 in T, 1e-2 rad); a full level at order 3 would show it
  converging.

The Chan 2012 cavity between two waveguides:

| | smoke, 1 mirror hole | full, 1 hole | full, 2 holes |
| --- | --- | --- | --- |
| free DOF | 330,165 | 1,102,209 | 1,145,148 |
| eigenmode: f, Q | 193.513915 THz, 69,550 | 193.503366 THz, 69,562 | 193.506791 THz, 209,116 |
| pole of the transmission against it: f, Q | 3×10⁻¹⁶, 2×10⁻¹⁰ | 2×10⁻¹⁵, 1×10⁻¹⁰ | 7×10⁻¹⁶, 1×10⁻¹⁰ |
| peak T; coupled-mode theory | 0.9740; 0.9734 (+7.0×10⁻⁴) | 0.9737; 0.9731 (+6.9×10⁻⁴) | 0.9731; 0.9741 (−1.1×10⁻³) |
| width against f0 / Q | −1.0×10⁻³ | −1.0×10⁻³ | −1.0×10⁻³ |
| R at the peak | 1.9×10⁻⁵ | 1.3×10⁻⁵ | 4.7×10⁻⁶ |
| Q_e per port; Q_rad | 1.41×10⁵; 5.2×10⁶ | 1.41×10⁵; 5.1×10⁶ | 4.24×10⁵; 1.6×10⁷ |
| energy outside the cavity mode at f0 | 1.8×10⁻⁴ | 1.8×10⁻⁴ | 5.9×10⁻⁵ |
| coefficients against x_nᵀ b / (λ_n - λ) | 7×10⁻¹¹ | 2×10⁻¹⁰ | 2×10⁻¹⁰ |
| time | 8 min (desktop, 4 threads) | 29 min | 61 min |

- **The mesh moves the cavity by −5.5×10⁻⁵ in f and +0.02% in Q, and the transmission follows the eigenmode** to
  10⁻¹⁵ in f at every level.
- **A second mirror hole triples Q** (2.09×10⁵, the eigenmode's estimate of 17 November 2.1×10⁵) through the
  coupling: Q_e per port ×3.0. The peak still agrees with coupled-mode theory, to 1.1×10⁻³.
- **The width is 1.0×10⁻³ below f0 / Q in all three**: it is read off a grid of a thousandth of a linewidth
  (`transmission.run_cavity`), and the points within half the maximum span one step less than the width.

**Ports with a window, 25 December 2026** (office desktop, smoke, order 2). A port can take a part of the cross-section
(`driven.ports.add(..., windows=)`): its slab is a box, and the mode is solved with PEC walls where the box cuts
through the model. The straight guide above at 194 THz (the quarter with two ports), the walls at a distance from the
silicon in y and z:

| walls at | T - 1 | R | phase of S21 against βL (rad) | n_eff | energy at the walls |
| --- | --- | --- | --- | --- | --- |
| whole cross-section | 1.6×10⁻⁴ | 3.7×10⁻⁶ | 3.2×10⁻³ | 2.41024 | |
| 0.65 µm | 1.9×10⁻⁴ | 3.2×10⁻⁶ | 1.8×10⁻³ | 2.41031 | 2.6×10⁻⁶ |
| 0.50 µm | −4.9×10⁻⁵ | 2.3×10⁻⁶ | 3.4×10⁻³ | 2.41029 | 4.3×10⁻⁵ |
| 0.35 µm | −7.5×10⁻⁴ | 2.4×10⁻⁶ | 1.0×10⁻² | 2.40899 | 6.7×10⁻⁴ |
| 0.20 µm | −9.9×10⁻³ | 1.1×10⁻⁵ | 0.15 | 2.38968 | 1.3×10⁻² |

- **The walls' error falls exponentially**, and from 0.5 µm on it is below the mesh's. "Energy at the walls" is the
  share within λ/20 of a wall (`ports.wall_share`); above 10⁻³ a warning says that the window is too narrow.
- **Two guides side by side** (`transmission.side_by_side`: 450 and 600 nm wide, 1.7 µm apart, a port of its own at
  both ends of each, two at the same x; windows 0.5 µm around the silicon; 399 thousand unknowns, 6.4 GB).
  `transmission.run_windows` at 194 THz, and the straight guide with its windows at 185, 194 and 205 THz:

  | | \|T - 1\| | R | phase against βL (rad) | power through the window, \|P - 1\| | light in the other guide |
  | --- | --- | --- | --- | --- | --- |
  | straight guide | 1.3×10⁻⁴ | 8.0×10⁻⁶ | 3.4×10⁻³ | 1.7×10⁻⁴ | |
  | 450 nm of the two | 1.8×10⁻⁴ | 5.9×10⁻⁷ | 3.3×10⁻³ | 1.5×10⁻⁴ | 3.6×10⁻¹² |
  | 600 nm of the two | 3.4×10⁻⁵ | 8.6×10⁻⁶ | 9.4×10⁻³ | 3.1×10⁻⁵ | 1.7×10⁻¹¹ |

  The phase of the wider guide is the mesh's: the slabs of its two ports, meshed differently, differ by 9×10⁻⁴ in
  n_eff. With the ports 1.7 µm apart instead of 1.1 it was 2.0×10⁻² rad.
- **Which mode of the slab is the guide's**: its Bloch phase is the same for every β + 2πm / length, so other modes
  are found at the same β. For the 600 nm guide the search took one (n_eff 2.427, 5.7×10⁻² of its energy at the
  walls): an unguided mode of the air in the window, which the PML would have damped in the whole cross-section. A
  mode is now taken only if it carries its power the way of β and holds the wave exp(iβx) (`ports._travels_with`);
  from three different first guesses the search then ends at the same n_eff, 2.499.

**Port modes from the cross-section, 25 December 2026** (office desktop, smoke). For a waveguide that does not change
along x, `driven.ports.add(..., solver="2d")` solves its cross-section for β at the driving frequency
(`driven.cross_section`) and projects the mode onto the 3D mesh of the port's slab. Against exact answers: the first
even and the first odd mode of a dielectric layer in a metal box, β to 10⁻⁶ (tests/test_driven.py). The straight guide
with full cuts, 1.1 µm between the ports, at 194 THz:

| width, order | port modes | T - 1 | R | phase of S21 against βL (rad) | n_eff | time per mode |
| --- | --- | --- | --- | --- | --- | --- |
| 529 nm, 2 | slab | 5.2×10⁻⁵ | 1.3×10⁻⁵ | −1.9×10⁻³ | 2.41135 | 12.6 s |
| 529 nm, 2 | 2D | 1.0×10⁻⁴ | 1.1×10⁻⁵ | −2.0×10⁻² | 2.41474 | 2.5 s |
| 529 nm, 3 | 2D | 2.4×10⁻⁵ | 3.2×10⁻⁷ | 1.8×10⁻⁴ | 2.41474 | 9.5 s |
| 400 nm, 2 | slab | 3.2×10⁻⁴ | 1.9×10⁻⁵ | 2.5×10⁻⁴ | 2.06658 | 13.9 s |
| 400 nm, 2 | 2D | −2.4×10⁻⁴ | 4.3×10⁻⁵ | −2.6×10⁻² | 2.07324 | 2.3 s |

- **The phase differs by the 3D mesh's error in β.** The light crosses the model with the β of the mesh, and the 2D
  solve gives that of the waveguide: 6 to 12 elements per wavelength in the cross-section change its n_eff by
  3×10⁻⁵ (529 nm) to 4×10⁻⁴ (300 nm, n_eff 1.393, whose field reaches the PML). At order 3 the difference is gone. The
  benchmark gives the phase of 2D ports a tolerance of its own, 0.1 rad.
- **With windows**, `transmission.run_windows(solver="2d")`:

  | | \|T - 1\| | R | phase against βL (rad) | power through the window, \|P - 1\| | light in the other guide |
  | --- | --- | --- | --- | --- | --- |
  | straight guide | 4.1×10⁻⁴ | 7.9×10⁻⁶ | 4.4×10⁻² | 2.8×10⁻⁴ | |
  | 450 nm of the two | 3.4×10⁻⁵ | 3.1×10⁻⁵ | 5.8×10⁻² | 3.4×10⁻⁴ | 8.0×10⁻¹¹ |
  | 600 nm of the two | 1.8×10⁻⁴ | 5.0×10⁻⁵ | 7.2×10⁻² | 4.6×10⁻⁵ | 1.7×10⁻¹⁰ |

- **The reflection has a floor** of a few 10⁻⁵ at order 2: the launched mode is not an exact one of the mesh. For
  smaller reflections, or the phase on a coarse mesh, the slab is the better choice, and it stays the default.
- **The power of a projected mode depends a little on the cut** it is taken at. Measured with its power at the
  launching cut, T was 4.2×10⁻³ too high (529 nm); each amplitude is now scaled with the power at the measuring cut.

**Not done**: mechanical ports (a Bloch slab of an elastic waveguide: the mechanics forms do not take a region yet);
the port mode's search costs 3 to 5 eigensolves of the slab per frequency (8 s on the desktop at smoke), which a
quadratic eigenproblem in the Bloch factor at the driving frequency would replace by one.

## Piezoelectric plate and cell

**Result: pass.** Every coupled quantity against the exact plate or bulk wave within 3e-7 at order 3, the
admittance within 5e-7 through resonance and antiresonance.

**15 December 2026.** `tests/test_piezo.py`. The plate is 1 µm thick, an AlN-like crystal with c along the thickness
(Tsubouchi's constants; BENCHMARK_DATA.md, "Piezoelectric and electro-optic constants"). Its side faces are mirror
planes, so that its thickness-extensional modes are those of an infinite plate. The model is a quarter, 0.2 × 0.2 µm,
meshed with maxh 0.1 µm at order 3. K² = e33²/(c33 ε33) = 0.0640; f0 = 5.5038 GHz without piezoelectricity. Exact
answers from IEEE Std 176-1987:

| quantity | exact | error |
| --- | --- | --- |
| first-order shift δf/f, open plate (`piezo.potentials`) | K²/2 | 4.7e-9 |
| the same, both faces grounded: fundamental; second harmonic | (K²/2)(1 − 8/π²); K²/2 | 1.1e-7; 2.8e-7 |
| coupled f_p, open (`mechanics.solve(..., piezoelectric=...)`) | f0 √(1 + K²) = 5.677207 GHz | 3.5e-9 |
| coupled f_s, both faces grounded | k_t² = (π/2)(f_s/f_p) tan((π/2)(f_p − f_s)/f_p): 5.535290 GHz | 3.0e-9 |
| one face floating, the other grounded | f_p | 3.5e-9 |
| C0 (`piezo.capacitance`) | ε0 ε33 A/t | 2e-14 |
| C_m of the fundamental (`piezo.transduction`) | residue of the exact Y at f_s | 1.7e-8 |
| Y at 1, 5.4, 5.6, 6.5 GHz (`piezo.admittance`) | jωC0 / (1 − k_t² tan x / x), x = ωt/2v^D | 1e-14, 5e-8, 5e-7, 9e-9 |
| Y of both faces as a two-port (`piezo.admittance(..., ["top", "bottom"])`) | Y [[1, −1], [−1, 1]], Y the one-port's | 1.4e-14 |
| Y of the lumped circuit (`piezo.lumped_circuit`) at f_s (1 ± 0.001), (1 ± 0.005) | the exact Y | 4.5e-4, 4.9e-4; 1.9e-3, 2.9e-3 |
| g_EO / g_PE on the open plate, p33 and r33 only | −r33 e33 / (ε0 ε33 p33) | below 1e-6 |
| Bloch cell: shear wave along x polarized along c (`bloch.solve(..., piezoelectric=True)`) | √((c44 + e15²/ε11)/ρ) k | below 1e-6 |

- The one-mode k² = C_m/(C0 + C_m) of the fundamental is 0.04995. The plate's (f_p² − f_s²)/f_p² is 0.04937: the
  higher odd harmonics also lower f_p. C_m itself is exact, as the residue of the admittance at its pole.
- With a quality factor (here 100), G = Re Y > 0 at every frequency tried: the plate takes power.
- The lumped circuit (16 December 2026) is C0 between the faces and the fundamental's L_m, C_m between them too:
  its charge goes from one face to the other. Its error is the other harmonics, which a one-mode circuit leaves
  out (1% of Y at low frequency). The Touchstone files of 2, 3 and 5 ports read back to round-off, and the
  SPICE and scqubits texts are checked line by line. The tools are not in the test environment (the QuCAT test is
  skipped without it); checked once in a scratch environment (scikit-rf 2.3.0, QuCAT 1.0.3, scqubits 5.0):
  - scikit-rf reads the Touchstone 2 files of the plate's one- and two-port Y (Q 1e3, 41 frequencies) and of a
    random 3-port to 1.4e-10 (the 9 digits written). It reads Y of a version 1 file as Y · R², its own files too
    (a 1 pF capacitor written by scikit-rf is read back as 15.7 S at 1 GHz): hence version 2 by default.
  - QuCAT, given the plate circuit's elements as written in its SPICE text: one mode at f_s √(1 + C_m/C0) =
    5.678924 GHz, to 2e-10.
  - scqubits, given the `to_scqubits` text (harmonic basis): the same mode to 4e-9. With a transmon across the
    electrodes (70 fF, E_J swept), the smallest splitting is 18.694 MHz against 2g = 18.700 MHz of
    `piezo.coupling_rate` with C_Σ = 70 fF + C0: −3.4e-4.
- The potential of a coupled mode equals the electrostatic solve on its displacement (`piezo.potentials`) to 1e-6.
- The first-order shift is not the coupled one: the open plate's exact shift is √(1 + K²) − 1 = 0.0315, against
  K²/2 = 0.0320 to first order.
- Fast: tests/test_piezo.py, 26 tests, takes about 20 s.

## Piezoelectric bulk waves

**Result: pass.** The three lowest modes of a periodic cell, with φ, within 1.3e-7 of the stiffened Christoffel
equation at smoke:

- LiNbO3 along z, y and x;
- GaAs along [111];
- AlN 45° off its c axis.

**15 December 2026.** `benchmarks.bulk_waves`.

- The cell is λ/8 × λ/10 × λ/10, periodic on all sides, k along x, `bloch.solve(..., piezoelectric=True)`, order 3.
- The reference is the Christoffel matrix with c + (e·n)(n·e)/(n·ε·n) (`stiffened_christoffel_matrix`), in the
  material's own constants, its crystal turned so the wave runs along x.
- LiNbO3's longitudinal wave along z is 7215.31 m/s in [Kovacs's constants](https://doi.org/10.1109/ULTSYM.1990.171403) and 7316 m/s in [Warner's](https://doi.org/10.1121/1.1910709).
- The case-1 check in tests/test_piezo.py is the same comparison in one direction.
- Smoke 2 s.

## Piezoelectric surface waves

**Result: pass.** Surface waves on five crystal cuts, free and metallized, in a Bloch cell:

- speeds within 3.6e-5 of the half-space at smoke, 6.4e-6 at full;
- K² within 1.5e-3 (relative) at smoke and 4.6e-4 at full, and GaAs [100]'s null at 1.6e-7 and 1.1e-8;
- the half-space's speeds within 0.07 % of the published ones, and K² within 0.9 % where the constants are those of
  the published value.

**24 December 2026, quartz's density.** `Quartz` has 2648 kg/m³ again, for its waves and for heat (IEEE UFFC: 2648.22),
where it had 2649. Its half-space speeds in the table are those of 2648: 3159.86 and 3158.02 m/s (were 3159.26 and
3157.43). At smoke the errors do not change: 3.6e-5 open, 1.5e-3 in K². The full run was not repeated.

**21 December 2026, the LiNbO3 cuts and quartz at full.** A workstation, 8 threads, 82 s:
`surface_waves.run("full", cases=["linbo3_yz", "linbo3_128yx", "quartz_st"])`. They had not been run at full since
the LiNbO3 cases moved to Warner's constants and quartz was added. All pass. The half-space speeds of quartz in the
table are corrected: they were 3159.86 and 3158.02 m/s, for a density of 2648 kg/m³, where `Quartz` has 2649. The
smoke errors do not change.

**15 December 2026.** `benchmarks.surface_waves`. The reference is the half-space solved by partial waves
(`half_space_speed`, the surface impedance of the four decaying Stroh waves) in the material's own constants; on an
isotropic solid it gives the root of Rayleigh's equation to 1e-10 (tests/test_piezo.py). The cell is λ/4 along x at
k = 2π/λ, thin along y (mirror faces where y = 0 is a mirror of the crystal, else periodic), 5λ of crystal clamped
below and 2λ of vacuum above the open surface; the shorted surface is a grounded electrode. Order 3.

| cut | v_open (m/s) | v_short (m/s) | K² | published v, K² | smoke: v, K² | full: v, K² |
| --- | --- | --- | --- | --- | --- | --- |
| GaAs (001)[110] | 2861.58 | 2860.69 | 0.0621% | 2864, 0.07% | 4.7e-6, 2.0e-4 | 3.1e-8, 8.0e-5 |
| GaAs (001)[100] | 2717.39 | 2717.39 | 0 | (0) | 5.0e-6, 1.6e-7 abs. | 1.6e-8, 1.1e-8 abs. |
| LiNbO3 YZ (Warner) | 3487.76 | 3403.75 | 4.818% | 3488, 4.8% | 3.5e-5, 1.1e-3 | 6.4e-6, 2.5e-4 |
| LiNbO3 128° Y-X (Warner) | 3994.80 | 3888.00 | 5.347% | 3992, 5.3% | 6.5e-6, 5.9e-5 | 2.8e-8, 8.1e-7 |
| ST-X quartz (Bechmann) | 3159.86 | 3158.02 | 0.116% | 3158; 0.11-0.16% | 3.6e-5, 1.5e-3 | 5.0e-6, 4.6e-4 |

- Published, GaAs: Aref et al., [arXiv:1506.01631](https://arxiv.org/abs/1506.01631), Table I, after Datta, *Surface Acoustic Wave Devices*
  (Prentice-Hall, 1986, ISBN 0-13-877911-2)
  (BENCHMARK_DATA.md, "Surface acoustic waves").
- Published, LiNbO3: Royer & Valier-Brasier, [*Elastic Waves in Solids 1* (2022)](https://doi.org/10.1002/9781119902942), Table 3.1, computed with Warner's constants, which the LiNbO3 cases now use
  (`LithiumNiobate(constants="warner")`).
  - The half-space against them: YZ −6.9e-5 in v and +0.4 % in K²; 128° Y-X +7e-4 and +0.9 %.
  - In Kovacs's constants (the default) the cuts are 3484.3 and 3975.6 m/s, with K² 4.38 % and 5.43 %. K² goes as e²,
    and the constant sets differ by about that much.
- Published, ST-X quartz: 3158 m/s (Aref, Royer). The published K² spread from 0.11 % ([Laude 2020](https://doi.org/10.1515/9783110641189), Table 5.6) to
  0.16 % (Royer), and no source gives its constants with it, so K² is a note. Ours is in [Bechmann's constants](https://doi.org/10.1103/PhysRev.110.1060) (`Quartz(rotation=...)`),
  cut at 42.75° about x.
- Aref's table heads its GaAs column {110}-<100>, but 2864 m/s and 0.07% are the (001)[110] cut's: (110)[001] gives
  2817 m/s and 0.017% in the same constants.
- Along GaAs [110] the shear-horizontal bulk wave (2484 m/s) is slower than the surface wave; the y mirror keeps it
  out of the cell's even modes, as it keeps it out of the half-space's (u_x, u_z, φ). Along [100] e is odd under
  the y mirror, φ goes with u_y, and the Rayleigh wave has no field: both surfaces give one speed.
- Smoke takes 2-3 s per cut (tests/test_benchmarks.py), full 25-40 s.

## Piezoelectric plates: Lamb and SH waves

**Result: pass.** The lowest guided waves of two plates at kh = 1.5, free and metallized, in a Bloch cell: every
mode in the window found, speeds within 4.5e-7 of the exact plate at smoke and 1.6e-9 at full, K² within 1.6e-6
(absolute) and 2.2e-6.

**15 December 2026.** `benchmarks.plate_waves`. The reference is the exact plate in the material's own constants
(`plate_speeds`): the generalized displacement and traction at one face carried to the other by exp(-i kh N), N
the Stroh matrix of the surface waves, and the four conditions on each face (traction free; φ grounded, or the
vacuum's D_3 = ±ε0 k φ). Its determinant has a fixed phase for real v, so the modes are sign changes. On an
isotropic plate it gives the roots of the Rayleigh-Lamb equations to 1e-9 (tests/test_piezo.py). The cell is λ/8
along x at k = 2π/λ, thin along y, the plate between 2λ of vacuum on each side, or with both faces grounded
electrodes. Order 3.

| plate | mode | v_open (m/s) | v_short (m/s) | K² | smoke: v | full: v |
| --- | --- | --- | --- | --- | --- | --- |
| GaAs (001) along [110] (Lamb waves) | A0 | 1657.46 | 1656.28 | 0.142% | 1.6e-8 | 2.0e-10 |
| | S0 | 4662.08 | 4658.68 | 0.146% | 1.8e-9 | 2.4e-11 |
| | next | 8649.30 | 8645.27 | 0.093% | 1.2e-7 | 1.6e-9 |
| X-cut LiNbO3 along y (Lamb and SH mixed) | 0 | 2201.49 | 2112.15 | 8.12% | 9.7e-8 | 5.4e-10 |
| | 1 | 4384.50 | 3658.24 | 33.13% | 4.1e-9 | 3.1e-11 |
| | 2 | 6655.37 | 6278.51 | 11.32% | 4.4e-9 | 7.5e-11 |
| | 3 | 10107.65 | 8602.02 | 29.79% | 4.5e-7 | 1.5e-9 |

- A cell λ/4 long put an extra mode into GaAs's window at 8086 m/s: the A0 wave of the folded wavevector −3k,
  traveling at about 2700 m/s, seen at k as 3 × 2700. At λ/8 the folded copies (1 − 8n) k lie above 7 times the
  slowest speed.
- **The exact plate against a published one.** Ostrovskii, Nadtochiy & Klymko ([arXiv 0712.1566](https://arxiv.org/abs/0712.1566),
  Table 1) tabulate the eight lowest modes of a Z-cut LiNbO3 wafer, 0.493 mm thick, along x, free surfaces with vacuum
  outside, in Auld's constants (Warner's), at k = 1/λ = 0.10 mm⁻¹ (`plate_waves.ostrovskii`, run with all cases):

  | mode | theirs (MHz) | ours (MHz) | rel. |
  | --- | --- | --- | --- |
  | SA1 | 3.6453 | 3.64536 | 1.7e-5 |
  | A1 | 4.3082 | 4.30639 | −4.2e-4 |
  | S1 | 7.1022 | 7.10618 | 5.6e-4 |
  | SS1 | 7.2573 | 7.25838 | 1.5e-4 |
  | S2 | 7.6129 | 7.61036 | −3.3e-4 |

  Their zero-order modes A0, SS0 and S0 (0.0560, 0.4376, 0.6268 MHz) are 2.8, 1.4 and 1.6 % above ours (0.0544,
  0.4315, 0.6166). That is what a k of 0.1015 rather than 0.10 mm⁻¹ gives (A0 goes as k², the others as k), so
  the table's k is rounded and those three are not compared. Tolerance 1e-3.
- **Joshi & Jin** ([J. Appl. Phys. 70, 4113 (1991)](https://doi.org/10.1063/1.349133)), Y-Z LiNbO3 in Warner's constants (`plate_waves.joshi_jin`):

  | | ours (m/s) | theirs (m/s) | rel. |
  | --- | --- | --- | --- |
  | surface wave, open | 3487.761 | 3487.8 | −1.1e-5 |
  | surface wave, shorted | 3403.745 | 3403.7 | 1.3e-5 |
  | plate, both faces open, h/λ = 250/52.5: A0 | 3482.367 | 3482.36 | 2e-6 |
  | S0 | 3494.672 | 3494.68 | −2e-6 |
  | plate, top shorted, bottom open, h/λ = 5: A0 | 3403.716 | 3403.7 | 5e-6 |
  | S0 | 3488.300 | 3488.3 | 1e-7 |

  Tolerance 3e-5. Here kh ≈ 30, and the first version of `plate_determinant` (the transfer matrix exp(−i kh N))
  drowned in round-off: its terms grow as e^{kh}, the determinant's sign flipped at random, and the roots moved by up
  to 0.5 m/s with the sampling. The partial waves are now each measured from the face they decay from, and the
  determinant divided back by those factors, so its phase stays fixed. The plates of the benchmark (kh ≤ 3) did not
  change.
- **Kuznetsova et al.** ([IEEE TUFFC 48, 322 (2001)](https://doi.org/10.1109/58.896145), Tables III and IV), Y-X LiNbO3 (`plate_waves.kuznetsova`):
  - The SH0 wave at nine hf from 234 to 1678 m/s, open and with one face shorted, and its K²; the A0 wave, open, at
    three hf. Each point is a root of the determinant at kh = 2π hf / v (`speed_at_hf`).
  - "Shorted" is one face: K² = 2(v_open − v_short)/v_open then matches all nine of theirs to 0.1 point, while both
    faces shorted gives up to 7.5 points more. They bring a conducting plane down onto one face.
  - Their constants are Kovacs's, and their speeds need ρ = 4628 kg/m³ [derived]. Then the shorted speeds agree to
    5e-5 (one point 1.7e-4) and the open ones to 1e-4, but 4.5e-4 and 2.5e-4 at the two thinnest plates. With our
    default density, Ogi's 4636 kg/m³, every speed is 0.09 % lower and K² the same.
  - The A0 speeds agree to 4e-4, 8e-4 and 7e-5. Tolerances 5e-4 (open), 2e-4 (shorted), 1e-3 (A0), 0.1 point (K²).
  - Four entries of Table III are unreadable in the scan and left out. Two printed K² (31.0, 30.0) differ from their
    own two speeds' (31.4, 30.3), so K² is compared with the latter.
- Smoke takes 1.5 to 3.5 s per plate (tests/test_piezo_benchmarks.py), the three published plates 4 s, full 35 to 90 s.

## Piezoelectric statics: a strip, a bimorph and a shear-actuated beam

**Result: pass.** `piezo.static` on three problems:

- the PZT-4 strip in pure bending, exact to 3e-14;
- the PVDF bimorph, 0.1 % from beam theory and 0.4 % from the MathWorks FE;
- the shear-actuated sandwich beam, 3.4 % (converged) from a published simulation, whose PZT-5H constants most likely
  differ from ours.

**15 December 2026.** `benchmarks.piezo_statics`; the problem data are in BENCHMARK_DATA.md, "Piezoelectric statics".

- **Strip** (Ansys VM231 after Parton et al.): PZT-4 poled along y, under σ_x = σ1 y at x = ±l. The solution is
  quadratic, so order 2 gives it to round-off. An eighth is modelled; u_y is held at the origin and φ pinned.
  - At (l, h): u_x −0.109533 µm, u_y 0.114930 µm, φ 27.37835 V, E_y −109.513 V/mm, all within 3e-14 of the exact
    solution.
  - Ansys's target is 27.378 V; Ansys's own result is 27.379 V.
  - VM231's constants reproduce its compliances s11, s13, d31, d33 and ε33^T to 3e-5.
- **Bimorph**: two 0.5 mm PVDF layers of opposite poling, 100 mm long, 5 mm wide, 100 V. 3D, 468 elements, order 2.
  - The tip deflection is 33.032 µm, against 3 d31 V L²/(8 H2²) = 33.0 µm and 32.90 µm from MathWorks's plane-stress FE.
  - Along the beam: 1.349, 5.336, 11.946, 21.178, 33.032 µm at 20 to 100 mm, the parabola of beam theory to 0.1 %.
  - [Phung-Van et al. 2014](https://doi.org/10.1016/j.commatsci.2014.04.068) list 34.51 µm analytic for the same beam in e31 = 0.046 C/m² (their Table 5). That is a
    different constant set (e31/E = 2.3e-11 against d31 = 2.2e-11 here), so it is not compared.
- **Shear beam** (Mahmud 2021, after [Benjeddou et al.](https://doi.org/10.1088/0964-1726/9/3/313)): 100 mm long, aluminium faces on a foam core, PZT-5H between 55
  and 65 mm poled along the beam, 20 V across the core. The electrodes are faces inside the solid.
  - Tip deflection, ours:

    | elements | order | tip deflection (nm) |
    | --- | --- | --- |
    | 2526 (4 mm) | 2 | 81.43 |
    | 2526 (4 mm) | 3 | 80.43 |
    | 15078 (2 mm) | 3 | 80.18 |

  - Mahmud ([arXiv 2110.11834](https://arxiv.org/abs/2110.11834)) has 82.965 nm, simulated, with a PZT-5H
    whose constants are not printed; ours are Auld's. The comparison is at 5 %.
- Smoke takes 1.5 s for the three; full about 1 min.
- Also in tests/test_piezo.py, against exact answers:
  - a free block under a voltage (u = S x, Q = −D_z A);
  - a loaded block as a sensor, with a floating electrode.

## Piezoelectric resonator: the PZT-4 cube

**Result: pass.** The two breathing modes of a 20 mm PZT-4 cube, shorted (f_r) and open (f_a):

- within 0.4 % of Abaqus's converged result;
- 2.2 % (the lower mode) and 0.2 % (the upper) from [Boucher's measurement](https://doi.org/10.1109/T-SU.1981.31270).

**15 December 2026.** `benchmarks.pzt_cube`.

- The model is an octant, in the class coupled to the electrodes ("sss").
- The constants are Boucher's own, as Ansys VM175 lists them.
- The breathing modes are the ones that move when the electrode is opened. Three other modes of the class (67.52,
  71.30, 88.41 kHz) carry no net charge and stay put.

| | f_r 1 | f_r 2 | f_a 1 | f_a 2 |
| --- | --- | --- | --- | --- |
| ours, order 3, 416 elements (kHz) | 65.101 | 88.137 | 79.807 | 93.577 |
| ours, order 4, 2190 elements | 65.101 | 88.136 | 79.806 | 93.577 |
| Abaqus C3D20E, 128 elements | 65.1 | 88.2 | 80.1 | 93.7 |
| Ansys SOLID226 (VM175) | 65.122 | 83.511 | 79.922 | 93.811 |
| measured (Boucher et al. 1981) | 66.56 | 88.01 | 81.59 | 93.41 |

- Ansys's second resonance (83.5 kHz) stands apart from every other code (Abaqus 88.2, Lerch 87.3, Boucher's FE 91.9).
- Lerch's and Boucher's own FE results (Abaqus Benchmarks 1.8.1) are 66.0/87.3/80.5/94.9 and 67.0/91.9/83.1/96.8 kHz.
- **Two electrode bugs** were found while building this case:
  - *A floating electrode cut by an odd mirror plane was partly held at 0 V.* Its vertices on the plane were held,
    the rest left free, so the electrode was not one conductor. In the cube's "asa" class this moved a mode from
    63.28 to 68.65 kHz. Such an electrode is at 0 V: its image across the plane is the same conductor at −V. Now
    all of it is held, and floating and grounded give the same modes to 1e-10 in those classes (tests/test_piezo.py).
  - *Charge, capacitance and admittance counted the images across odd planes,* where the image carries the opposite
    charge on the other half of the same electrode or on the opposite one. They now count only the images across even
    planes (`terminal_images`); the static block's charge is exact.
  - Both were in code not yet released, so CHANGELOG has no entry.
- A floating electrode touching a driven one is refused: it cannot be both.
- Smoke (order 3, 2.5 mm) takes 2 s; full (order 4, 1.5 mm) about 30 s.

## Piezoelectric resonators: PZT-5H disks against d/t

**Result: pass.** The two lowest series resonances of electroded PZT-5H disks, d/t from 0.2 to 5, against Kunkel,
Locke & Pikeroen ([IEEE TUFFC 37, 316 (1990)](https://doi.org/10.1109/58.56492)):

- mode 1 within 1.1 %;
- mode 2 within 3.3 %, below theirs throughout.

**15 December 2026.** `benchmarks.pzt_disks`.

- Their disks are 2.54 mm thick, in `PZT("PZT-5H")`'s constants (their Table I), computed with axisymmetric linear
  triangles on a 6 × 22 mesh, which they estimate is 1.5–2 % high at d/t = 7.
- Ours is a 3D octant in the class coupled to the electrodes. The series resonances are the shorted modes that move
  when the electrode is opened, as for the cube. Order 3 and order 4 agree to 1e-4.
- The reference is one printed value (mode 1 at d/t = 0.2) and nine read off their Fig. 2 at 400–800 dpi, to about
  ±0.012 in Ω = f/f0, f0 = 344.7 kHz:

| d/t | mode 1, ours | theirs | mode 2, ours | theirs |
| --- | --- | --- | --- | --- |
| 0.2 | 1.5207 | 1.538 (printed) | | |
| 1 | 1.3513 | 1.36 | | |
| 2 | 0.9562 | 0.964 | 1.4966 | 1.548 |
| 3 | 0.6892 | 0.682 | 1.3867 | 1.408 |
| 4 | 0.5310 | 0.53 | 1.2028 | 1.215 |
| 5 | 0.4300 | 0.43 | 1.0292 | 1.036 |

- Mode 2 is furthest below theirs (3.3–3.7 % from d/t = 1.6 to 2). That is where it is the strongly coupled mixture of
  the length expander and the first radial mode, varying fastest through the thickness: there their coarse linear
  elements are stiffest. This is an explanation, not a check.
- The tolerance is 4 %. Their coupling coefficients (Fig. 6) are not compared.
- The default test runs d/t = 0.2 and 3 (3 s); all of them take 9 s, with `-m slow`.
