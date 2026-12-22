# Meshing and PML

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Mesh targets

**Result.** Smoke is enough for 0.1% in frequency and about 0.5% in g0 on the [Chan 2012](https://doi.org/10.1063/1.4747726) and [Chen 2026](https://doi.org/10.1038/s41467-025-67956-2)
cavities, medium for 5e-4 in f_m, and beyond that order 3 on medium's sizes. The targets stay. netgen's elements
need factors of 0.7 (regions) and 0.5 (features) on the sizes asked for.

### The mesh targets, calibrated

**13 November 2026.** The targets were set by judgement at first and called provisional until there were
convergence runs. None of those runs asks for another preset number: the targets of smoke, medium and fine, and the size
factors (`MESHER_SIZE_FACTOR` 0.7, `FEATURE_SIZE_FACTOR` 0.5), stay as they are and are no longer provisional. What did
need changing was not a target: the refinement of `snowflake.cavity`'s rounded corners, now radius / 3 in the core.

Relative change of each quantity, the largest over the runs of "Chan 2012 cavity: mesh convergence" and "The Chen
2026 cavity's mesh convergence":

| preset | Chan 2012 cavity, against fine | Chen 2026 cavity (grading 0.6) |
| --- | --- | --- |
| smoke | f_o 1.3e-4, f_m 6.8e-4, g0 4.5e-4 | against medium: f_o 5.7e-5, f_m 5.2e-4, g0 2.9e-4; any one target raised: f_o 4e-4, g0 7e-4, f_m 1.1e-3 (11 MHz, the fillets and the grading) |
| medium | f_o 8.5e-5, f_m 3.4e-4, g0 2.2e-4; order 3 on its sizes: under 4e-6 in f, 3e-5 in g0 | the reference above |
| fine | the reference | not run |

- **Smoke is enough for 0.1% in the frequencies and about 0.5% in g0** on these two cavities. Its largest error
  is in f_m of the snowflake cavity, 11 MHz, from the fillets and the grading; the
  default fillet refinement takes out most of the fillets' part.
- **Medium is for 5e-4 in f_m.** For 1e-4 or better, order 3 on medium's sizes, not finer order-2 meshes.
- **Two targets do not matter here:** the mechanical points per wavelength (the optical ones set the size) and
  the PML layers.
- **The features reach their targets:** every feature of the Chan meshes; on the snowflake cavities at smoke the
  worst is the C-hole gap at 1.91 of 2 elements across.
- **Not covered:** fine on a snowflake cavity; Q, which moves by up to 3% between these meshes; the bands of unit
  cells, whose tolerances are their own (`benchmarks/references.toml`); the PML strengths (`Structure.pml`).

### Mesh targets: a size factor for features

**10 November 2026.** Office desktop; Chan 2012 cavity and a tethered zipper of the group (6 optical holes). The
runs on the simulation computers showed features below target at every preset (the zipper gap at 1.58, 2.18 and
3.52 elements across for targets 2, 3 and 5).

- The features that miss are those smaller than their region's elements: the elements their probe lines cross
  were 1.5 to 1.9 times the size asked for, against 0.7 to 1.0 times for features no finer than the region. So
  `MESHER_SIZE_FACTOR` (0.7, measured on region sizes) was too large for sizes given at points (`RestrictH`).
- Three times denser refinement points change nothing; half the size asked for doubles the counts.

Worst feature of each group against its target (minimum / median), before and after the feature factor of 0.5:

| | 0.7 (before) | 0.5 (`FEATURE_SIZE_FACTOR`) | elements |
| --- | --- | --- | --- |
| Chan cavity, smoke | perimeter 0.89/1.04, width 0.96/1.24, web 1.31/1.90 | perimeter 1.10/1.36, width 1.34/1.51, web 1.61/2.11 | 18,957 → 22,962 |
| Chan cavity, medium | perimeter 0.75/0.91, width 0.92/1.08, web 1.28/1.63 | perimeter 1.10/1.19, width 1.29/1.48, web 1.69/2.06 | 28,795 → 37,882 |
| zipper, smoke | gap 0.80, perimeter 0.84/0.92, width 1.05/1.30 | gap 1.00, perimeter 1.12/1.17, width 1.25/1.60 | 42,462 → 47,080 |
| zipper, medium | gap 0.75, perimeter 0.74/0.86, width 0.87/1.18 | gap 1.07, perimeter 1.05/1.18, width 1.25/1.57 | 91,551 → 101,832 |

The Chan 2012 cavity at smoke (23,622 elements, every feature on target) then moves onto the full-level run:

| | smoke, before | smoke, with the factor | full level (9 November) |
| --- | --- | --- | --- |
| f_o | 193.551 THz | 193.514 THz | 193.517 THz |
| f_m | 5.1509 GHz | 5.1466 GHz | 5.1464 GHz |
| m_eff | 137.1 fg | 138.4 fg | 136.7 fg |
| g_MB, volume / surface form | 69.9 / 65.9 kHz | 70.2 / 68.7 kHz | 70.2 / 69.7 kHz |
| g0 | 1037.5 kHz | 1038.3 kHz | 1038.3 kHz |

Notebook 3's model (offset zipper, 8 optical holes) grows from 359k to 422k optical unknowns, 5.1 GB predicted,
inside the office desktop's 8.5 GB limit.

### Mesh targets: first measurements

**6 November 2026.**

- An element "size" is the edge of a regular tetrahedron of the same volume. netgen's elements came out about 1.4
  times the size asked for where nothing else limits them, so the mesher asks for 0.7 times the size the targets
  imply (`MESHER_SIZE_FACTOR`).
- "Elements across" a feature is its length divided by the mean size of the elements its probe line runs through.
  Counting the elements crossed gave about twice the value.

## Thin-feature detection

**Result.** With the declarations removed, detection finds the slab, webs and widths of the nanobeam and snowflake
builders, and the tip-to-tip webs of rounded snowflakes. With differently placed samples a few features of a cavity
still change (8 of the shortened Chen cavity's). Not found: the width of a hole whose wall is one face.

### Thin-feature detection on rounded snowflakes

**11 November 2026.** Smoke, declarations removed, `detect.detected_features` on the builder structures.

- **Missed webs.** On notebook 5's shortened Chen cavity the tip-to-tip webs (100 nm) were found 5 times, for
  139 segments at a 215 nm narrowing. The tip of a filleted arm is two quarter arcs, and the checks on the samples
  counted the other quarter as a wall in the way. Now 352 segments at 100 nm, and webs at all 15 heights of the
  C-hole cell instead of 1 (`tests/geometry`).
- **Cuts taken for features.** A pad wall and the slab's top face in the next cell, nearest at the periodic face,
  gave an air feature that the mesh report could not find. Such pairs are now refused (`_continued_closer`): 64
  on the Chen C-hole cell.
- **Dependence on the samples.** Detection repeats exactly. With a differently placed sampling mesh, the features
  (lost, new) with no counterpart in the other run:

| structure | before | now |
| --- | --- | --- |
| Chan 2012 cavity | 0, 2 | 0, 0 |
| rounded snowflake cell | 0, 2 | 0, 0 |
| Chen C-hole cell | 10, 5 (of 235 pairs) | 5, 9 (of 1,046) |
| shortened Chen cavity | 13, 3 | 8, 0 |
| the same, different sides | 28, 1 | 8, 1 |

  What still changes: 91 nm webs whose candidate segments end 4 nm off a tip's apex, and 22 nm cuts whose end
  lies just over 1 nm off the cut edge. A wider angle for walls behind an end (60° for 30°) doubled the pairs and
  changed as many features, so it was left out.

### Meshes that repeat, and thin-feature detection

**10 November 2026.** Smoke.

**The first mesh of a structure differed from every later one.** Meshing the same Structure twice gave 1,746 and
then 1,693 elements for the Chan 2012 cell, 2,055 and 2,044 for the snowflake cell, 23,636 and 23,470 for the
Chan cavity; after that the count stayed put. netgen reuses an OpenCASCADE triangulation of the shape if there is
one, and the first mesh leaves one behind. `meshing.generate` now triangulates first
(`shape.MakeTriangulation()`), so every mesh of a structure is the same for the same settings. The benchmarks'
recorded numbers were first meshes and moved a little; the new smoke values are in their sections.

**Detection** (`experimental/detect.py`): pairs of faces of a region closer than target × the region's element
size, from a netgen surface mesh as samples and OCC's exact distance. Periodic faces and faces between two regions
of the same material are transparent; a pair is a feature only if its whole segment runs through the region,
clear of the walls. With the declarations removed:

| builder | found in the silicon | time |
| --- | --- | --- |
| Chan 2012 cell | slab 220 nm, web 271 nm, beam beside the hole 82 nm | 0.7 s |
| Chan 2012 cavity | slab 220 nm, webs 130-271 nm, beam beside the holes 81-86 nm | 5 s |
| Safavi-Naeini snowflake cell | slab 220 nm, the three webs 80 nm (across the periodic faces), arm widths 75 nm (air) | 4 s |

- Not found: the width of a hole whose wall is one face, or one surface split by a mirror or periodic face. That
  is left to the declared outline.
- With the declarations kept, every builder's detected features are on target on the first mesh, with two
  exceptions, fixed: the snowflake cell declared the width of one arm only (the other five had 0.9-1.4 elements
  across; it now declares all six, 3,105 elements for 2,055), and the tethered zipper's supports had a "71 nm"
  feature at the face where the beam leaves the PML.

## Swept PML layers around a cylinder

**Result.** The swept cylinder with 0.75 µm of air and 2j over 0.5 µm is the nanobeam default: Q within 2.5% of the
tetrahedral box at a quarter of its memory. Found on the way: mirrored prisms turned the PML into a negative medium
(fixed).

**9 November 2026.** `nanobeam.cavity(design, pml_shape="cylinder", pml_mesh="swept")`, Chan 2012, 5 layers of 0.1
µm. `pml_study/run_pml_study.py` on a workstation.

**The layers.** netgen's boundary layers alone are 0.044 to 0.082 µm thick at the mirror planes, for 0.5 µm
elsewhere. After `meshing._sweep_radially`: 0.497 to 0.503 µm everywhere, layers 0.093 to 0.104 µm, the PML volume
within 0.1% of the exact cylinder, no folded elements. The box needs no repair.

**Finding: the swept prisms turned the PML into a negative medium.** netgen's swept prisms are mirrored (det J <
0). Without a PML, NGSolve integrates over |det J|; with the PML set it assembles with the signed det J, so every
mirrored PML element contributed with the wrong sign, as if the PML had negative ε and μ. A surface wave then
binds to the face where the PML starts: the cavity mode's |E|² rose to 7e-2 of its peak towards the PML, where
with tetrahedra it fell to 5e-8, and up to 51% of the mode's energy was in the PML (Q 7.9e3, g0 557 kHz). The
sum of a PML mass matrix showed it: −0.28 + 20.4i with tetrahedra, +0.55 − 20.4i with the swept prisms. The fix:
the forms multiply their integrands by the element's orientation in the PML regions (`problem.pml_orientation`).
Prisms also get an explicit quadrature rule.

After the fix, the published cavity at smoke:

| | optical Q | in the PML | mechanical Q | in the PML | optical unknowns |
| --- | --- | --- | --- | --- | --- |
| box, tetrahedra | 6.2e5 | 1.7e-6 | 2.3e7 | 4.0e-8 | 344k |
| box, swept | 6.33e5 | 1.7e-6 | 2.22e7 | 4.2e-8 | 200k |
| cylinder, swept | 6.3e5 | 1.7e-6 | 2.22e7 | 4.2e-8 | 188k |

**PML study**: Chan 2012 with `total_holes=14`, a longer mirror, so the PML matters. Optical Q (optical unknowns)
at smoke; the share of the mode in the PML is 4e-5 to 6e-5, 2e-6 and 2e-7 at the three air thicknesses, for every
variant:

| variant | 0.5 µm of air | 0.75 µm | 1.0 µm |
| --- | --- | --- | --- |
| box, tetrahedra | 1.62e6 (383k) | 1.39e7 (463k) | 1.57e7 (604k) |
| cylinder, tetrahedra | 1.45e6 (324k) | 1.87e7 (367k) | 1.56e7 (456k) |
| box, swept | 2.22e7 (233k) | 1.52e7 (264k) | 1.45e7 (249k) |
| cylinder, swept | 1.51e7 (234k) | 1.55e7 (267k) | 1.47e7 (266k) |

At full level (medium; memory is PARDISO's prediction):

| air (µm) | variant | optical Q | in the PML | g0 (kHz) | optical unknowns | memory (GB) | s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.5 | cylinder, swept | 1.57e7 | 3.9e-5 | 1038.5 | 412k | 5.4 | 314 |
| | box, tetrahedra | 6.82e6 | 5.7e-5 | 1038.2 | 896k | 13.7 | 367 |
| 0.75 | cylinder, swept | 1.544e7 | 1.6e-6 | 1038.4 | 439k | 5.8 | 363 |
| | box, tetrahedra | 1.538e7 | 2.0e-6 | 1038.2 | 1149k | 19.5 | 917 |
| 1.0 | cylinder, swept | 1.579e7 | 1.6e-7 | 1038.2 | 471k | 6.2 | 389 |
| | box, tetrahedra | 1.583e7 | 1.7e-7 | 1038.4 | 1412k | 25.0 | 989 |

- **0.5 µm of air is too little**: Q is off by up to a factor 10. From 0.75 µm on, all variants agree (1.54e7 to
  1.58e7 at full level).
- **The PML does not affect f_o** (within 0.01%), f_m or g0 (1037.2 to 1038.5 kHz).
- **The swept cylinder with 0.75 µm of air** against the tetrahedral box with 1.0 µm: Q 2.5% lower, 3.2 times
  fewer unknowns, a quarter of the memory, 2.7 times faster.
- With 14 holes Q_o reaches 1.5e7, against 6.2e5 for the published mirror and 2.2e7 in the paper: the mirror
  limits Q.

**PML strength and thickness** (`--pml-check --level full`: cylinder, swept, 0.75 µm of air):

| PML | α·d (µm) | optical Q | in the PML | optical unknowns |
| --- | --- | --- | --- | --- |
| 1j over 0.5 µm | 0.5 | 1.5505e7 | 1.06e-6 | 439k |
| 2j over 0.5 µm (default) | 1.0 | 1.5438e7 | 1.59e-6 | 439k |
| 1j over 1.0 µm | 1.0 | 1.5410e7 | 1.06e-6 | 506k |
| 2j over 1.0 µm | 2.0 | 1.5384e7 | 1.60e-6 | 506k |

Q drops 0.8% from α·d = 0.5 to 2.0 µm; f_o, f_m and g0 (1038.37 kHz) are the same to the digits printed. The
default 2j over 0.5 µm stays: α·d = 1.0 µm, the Mie sphere's criterion, at the lower unknown count.

**The defaults from this** (since 10 November): `nanobeam.cavity` uses the swept cylinder with 0.75 µm of air and
2j over 0.5 µm. The layers follow the preset (`meshing.swept_layers`: fine 6, smoke and medium 5). The beam inside
the PML has 10.7 points per wavelength at medium, measured with each prism as the three tetrahedra that fill it.

## The mechanical PML of omc_ngs

**Result.** In NGSolve 6.2.2608 a PML does not reach the stiffness of a `VectorH1` field, so the mechanical PML of
omc_ngs and the group's earlier code was mass without stiffness. phofo_sim uses three scalar `H1` fields.

**6 November 2026, corrected 10 November.** In NGSolve 6.2.2608, `mesh.SetPML` is applied to the gradient of a
scalar `H1` field and to the curl of an `HCurl` field, but with it set, `Grad` of a `VectorH1` field contributes
nothing to the stiffness in that region ("Ren2020 migration test"). The mass matrix picks up the complex volume
factor.

- omc_ngs and the group's earlier code used `VectorH1`: their "PML" in the side silicon was mass without
  stiffness. This affects mechanical Q, and the frequencies and g0 of modes that reach the side silicon; not the
  optics.
- phofo_sim builds the displacement from three scalar `H1` fields. Without a PML this gives the identical matrix;
  with a PML the stiffness is stretched (`test_the_pml_reaches_the_mechanical_stiffness`).

## Thin films as prisms (model.Film)

**Result: pass (volume, names, C); on Stockill's gap not yet converged.** `model.Film` grows a thin film as prism layers on a face of
a 3D model (netgen's boundary layers), where tetrahedra would need elements as small as the film's thickness. Not to
be confused with `mesh.film`, which meshes a whole model of films in prisms. 15 December 2026, `tests/test_mesh.py`:

- A 40 nm strip on a block: the film's volume 0.006 µm³ exactly; no temporary names left; its capacitance within 5%
  of the same strip drawn in tetrahedra (85.9 aF against 84.1), the frequencies within about 1%, with 3298 elements
  against 4099.
- A thin film declared `whole_region` is warned about (it filled Stockill's block with millions of tetrahedra).
- Two films in one region, beside different solids, keep their own names (the first version named a film's edges
  by region, which tied Stockill's two electrodes together).
- [Stockill 2022](https://doi.org/10.1038/s41467-022-34338-x) with its MoRe as films: at smoke 34k elements (4352 prisms), C 0.226 fF and k² 2.80e-6, at full
  0.211 fF and 3.11e-6; with tetrahedral MoRe 0.197 and 3.52e-6 at smoke, 0.195 and 3.53e-6 at full. The tetrahedra
  are converged and the films move towards them, but at the medium mesh are still 8% (C) and 12% (k²) apart: on a
  58 nm gap the films need finer in-plane elements than their crystal's face gives them. Open
  ([Stockill 2022](piezoelectric-devices.md#stockill-2022-gap-on-a-more-resonator)).
- netgen ends a layer only on mirror planes and outer walls (a patterned edge inside a face crashes it), so the
  layer is grown over the whole crystal|vacuum surface, the rest of it as vacuum; narrow gaps need
  `limit_growth_vectors`.
