# Code against code

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

## Ren2020 migration test

**Result: pass.** On the same discrete problem phofo_sim and omc_ngs agree to 1e-14 in the modes and 3e-10 in g0. As
omc_ngs ran it, its mechanics differs by design: its side silicon had no stiffness.

**10 November 2026.** Office desktop, 1 min 42 s. `tests/manual/test_ren2020_migration.py` (not included): omc_ngs's small
Ren2020 test cavity (3 defect cells, 1 mirror cell, 2 rows; 12.5k elements, order 2), built and solved by omc_ngs,
then handed to phofo_sim through `Model.from_mesh` with omc_ngs's constants.

**The same discrete problem** (the mesh straight, no mechanical PML, the outer wall free as in omc_ngs): the six
mechanical modes between 10.090 and 10.348 GHz agree to 1e-14, the optical mode to 1.1e-15, and g0 to 3.1e-10 for
every mode (g_MB 7.72 to 728.81 kHz, g_PE 16.80 to 423.21 kHz).

**Since the g0 mass fix** phofo_sim counts every moving solid in the mass and the shape derivative; omc_ngs counts
only "si". Converted to omc_ngs's mass (`_to_omc_ngs_mass`: a factor 1.007 for the main mode to 1.44 for the
first), g0 differs by 6.7e-4, 7.7e-5, 8.9e-6, 2.1e-5, 7.3e-6 and 1.4e-6 for the six modes. The test asserts 1e-5
for the main mode and 2e-3 for the others.

**As omc_ngs ran it** (curved, its mechanical PML) the main mode differs by design: 10.196979 against 10.202816
GHz (5.7e-4), g_MB 830.49 against 829.09 kHz, g_PE 489.32 against 487.32. Three causes:

- **omc_ngs's side silicon has no stiffness.** With `SetPML` set on a region, `Grad` of a `VectorH1` field
  contributes nothing to the stiffness there, for any PML strength: omc_ngs's stiffness for u = (x, 0, 0) is that
  of `si` only, 0.6238 of the solid. Its "PML" was mass without stiffness ("The mechanical PML of the initial
  exploration").
- **phofo_sim clamps the beam at the outer wall** (the model contract); omc_ngs leaves it free.
- **Quadrature on folded elements**: 79 curved elements fold over, and the two codes integrate them with
  different rules (2p + 2 against NGSolve's default).

For the omc_ngs Ren2020 results: the optics stand. Mechanical modes that reach the side silicon are off by 1e-3
to 4e-3 in frequency and entirely in g0; the main defect mode by 6e-4 and 0.3% on this mesh. Its g0 is also too
large by √(whole mass / mass in "si"): 0.7% for this main mode.

## `geom.slab` against the nanobeam builders

**Result: pass.** `slab.planar` gives the [Chan 2012](https://doi.org/10.1063/1.4747726) beam and zipper the volumes, features and PML of the nanobeam
builders, and their modes to 1e-4 (cavity) and 2e-5 (zipper).

**12 November 2026.** Smoke, 4 threads. The Chan 2012 beam and zipper drawn for `slab.planar` (rectangles
and ellipses, `continues="x"`, `air=0.75`) against `nanobeam.cavity` and `nanobeam.zipper(gap=0.1)` with
`pml_shape="box", pml_mesh="tetrahedra", air=0.75`. The builders share no geometry code: the slab makes its plate
in 2D and extrudes it, declares its features from the drawing, and finds the mirror planes itself.

| | `nanobeam.cavity` | `slab.planar` | `nanobeam.zipper` | `slab.planar`, two pieces |
| --- | --- | --- | --- | --- |
| volume si (µm³, on the mesh) | 0.1204735 | 0.1204732 | 0.2409471 | 0.240947 |
| PML start (x, y, z) | 5.014, 1.0145, 0.86 | the same | 5.014, 1.329, 0.86 | the same |
| features (gap, webs, widths, outlines, PML) | 11, 12, 12, 4 | the same | 1, 11, 12, 12, 4 | the same |
| elements across the gap (target 2) | | | 1.82 | 1.51 |
| elements | 38,243 | 38,606 | 62,180 | 61,323 |
| modes, 4.5 to 5.7 GHz | 5.1466, 5.3514, 5.5793 | 5.1460, 5.3514, 5.5791 | 4.9293, 5.1464, 5.2787, 5.3516, 5.5721, 5.5791 | 4.9292, 5.1465, 5.2786, 5.3517, 5.5720, 5.5791 |
| Q of the cavity's modes | 2.34e7, 5.79e5, 1.02e4 | 2.36e7, 5.79e5, 1.02e4 | | |

- The air, PML and si_pml volumes agree to the digits printed; no feature is missing in any of the meshes. The
  frequencies differ by 1e-4 (cavity) and 2e-5 (zipper), from the meshes. The optics and g0 were not compared:
  the physics sees only the Model.
- The zipper's two classes in y give the same six frequencies in both models: nothing joins the beams.
- Both zipper gaps are below the smoke target; denser probe lines (34 and 51 for 26) gave 1.51 and 1.57 elements,
  so their spacing is not what limits it.
- Also checked: a run saved from a slab loads back rebuilt and recurved (frequencies to 1e-14); `ps.check_structure`
  passes on an octant, a model without in-plane mirrors, a plate that continues on all four sides, a free disk
  with a pair of holes, and pieces that share sides (`tests/geometry`).
- The plane geometry is Shapely's. Against the first version (KD-trees on sampled outlines), on seven designs:
  the same feature names, web and edge lengths within 0.003 nm.

## `slab.from_gds` against the fab JSON

**Result: pass.** A zipper read from a layout has the design file's gap, widths and holes to 0.05 nm, the same
mirror planes, and 14 modes within 9e-5 of the same beams built from the design file. The optics was not compared.

**21 December 2026.** Smoke, 4 threads, notebook 7 (69 s, at most 2.45 GB). Device YF4 of [Jansen et al. 2026](https://doi.org/10.1021/acsphotonics.5c03092), from
the published design file (`examples/data/YF_gapsweep_sepsweep_plus1tethdisp.json`, device 3). There is no layout
of it in the package, so `examples/data/write_yf4_gds.py` draws it from the design file and writes
`YF4_single_device.gds` (layer 0, in metres, 0.1 nm grid; the silicon cut around each hole, a polygon of 76 to 112
corners). The check is therefore a round trip through GDS, not a check of the e-beam layout: `slab.from_gds` reads
one piece of silicon with 90 holes, all recognised as ellipses (within 0.047 nm), and the slot.

| | design file, `nanobeam.zipper` | layout, `slab.from_gds` |
| --- | --- | --- |
| gap, beam width | 200 nm, 530 nm | 200.00 nm, 530.00 nm |
| holes | 2 × 45 | 2 × 45: centres and semi-axes within 0.04, 0.04 and 0.05 nm |
| mirror planes | x, y, z | x, y, z |
| modes compared | 14 | the same to 9.0e-5 at most |

- **With its supports** (half-length 13.182 µm about the centre: the mini-tethers, the notch blocks and part of
  each tether): one piece with 91 holes (the gap a slot), mirror planes x and y found; the slot 200 nm across, 45
  probe lines.
- **Not read**: curved outlines other than ellipses (snowflake fillets, C-holes) have not been tried.

## The device builders: one-sided cavities, sloped walls, chains and layered cells

**Result: pass.** Each new builder reproduces what it replaces or a model it must equal.

**16 December 2026.** Smoke, 4 threads.

- **`nanobeam.cavity` without the plane x = 0** (`mirror_x=False`, the default for a one-sided hole list): the Chan
  2012 cavity modelled whole against its octant, 193.5193 against 193.5147 THz (2.4e-5), Q 6.29e5 both, all its
  light in the defect both (42k against 23k elements). Chiappina's one-sided OMC (`chiappina2023.omc_design`):
  188.37 THz, Q 2.4e6.
- **Sloped walls** (`primitives.extrude(sidewall=)`): a tapered rectangle matches the analytic frustum to 1e-12 and
  Weaver's hand-written frustum exactly. Filleted chain cells and plates with circular and elliptical holes match
  the volume of the outline moved along its normal (Simpson on the offset areas) to 1e-5.
- **`geom.chain`** reproduces Chiappina's shield cell and chain outlines, [Jiang 2019](https://doi.org/10.1364/OPTICA.6.000845)'s shield cell and
  Arrangoiz-Arriola's mirror cell and cavity beam: the same polygons and volumes to 1e-16; smoke meshes of 2861
  against 2864, 3957 against 3626 (the sloped tether faces cut from longer lofts) and 6741 against 6741 elements.
  The three benchmarks now build them with it: the shields' complete gaps at smoke move by 5e-4 (Jiang) and 5e-5
  (Chiappina), and `tests/test_chain.py` holds the cells to the hand-built volumes and outlines.
- **`layered.cell`** in `surface_waves`, `plate_waves` and `sarabalis2020`: the same solids, faces and meshes; the
  smoke values unchanged to 4e-9 or better. [Shao 2019](https://doi.org/10.1364/OPTICA.6.001498) and Sarabalis with `bloch.modes_at` (Shao's `cell_modes`
  moved): unchanged to 1e-11.

## Plane waves on periodic cells: gratings and metasurfaces

**Result: pass.** `driven.incidence` on a `geom.metasurface` cell (solve/driven/periodic.py: scattered field on the
layer stack's exact field, Bloch phases from the wave, orders projected over the regions above and below):

- a uniform film drawn as a pattern gives the transfer matrix's R within 6.6e-4 and closes the energy balance within
  1.1e-3 on the fine mesh, order 3, at four incidences (smoke, order 3: 2.7e-3 and 1.3e-3);
- [Li & Haggans 1993](https://doi.org/10.1364/JOSAA.10.001184)'s gold-like lamellar grating gives their R₀ and R₋₁
  within 6e-6 in TE and TM on the fine mesh, order 3, and within 4e-4 at smoke; in TE these are [Granet 1999](https://doi.org/10.1364/JOSAA.16.002510)'s
  values with his labels exchanged;
- [Li 1997](https://doi.org/10.1364/JOSAA.14.002758)'s checkerboard gives eight of his nine transmitted orders within
  0.022 percentage points on the fine mesh, order 3, and T₀₀ 17.571% against his 17.486%; Demésy et al.'s FEM had
  17.577%, so the 0.085 that is left is most likely the truncation of Li's FMM, not this mesh.

18 December 2026, a workstation, 16 threads,
`python metasurface/run_metasurface_check.py --threads 16 --memory-gb 205` (7 minutes in all):

| | smoke, 2 | smoke, 3 | medium, 2 | medium, 3 | fine, 2 | fine, 3 |
| --- | --- | --- | --- | --- | --- | --- |
| film: largest \|dR\| | 1.8e-2 | 2.7e-3 | 5.0e-3 | 6.7e-4 | 2.4e-3 | 6.6e-4 |
| film: largest \|R + T − 1\| | 3.9e-2 | 1.3e-3 | 7.7e-3 | 1.0e-3 | 5.2e-3 | 1.1e-3 |
| film: unknowns | 13,485 | 30,780 | 34,518 | 84,068 | 96,924 | 187,560 |
| grating TM: R₀ − 0.8484781 | +8.7e-4 | +1.6e-4 | +3.5e-4 | +6.4e-6 | +1.7e-4 | +3.1e-6 |
| grating TM: R₋₁ − 0.1015545 | −1.2e-4 | −4.5e-5 | −3.2e-5 | −1.2e-6 | −4.2e-5 | +5.6e-7 |
| grating TE: R₀ − 0.1317092 | −1.9e-3 | −4.3e-4 | −5.3e-4 | −2.5e-5 | −2.8e-4 | −5.7e-6 |
| grating TE: R₋₁ − 0.7342789 | +2.5e-3 | +3.6e-4 | +9.1e-4 | +1.5e-5 | +3.4e-4 | +4.6e-6 |
| grating: unknowns | 77,058 | 113,524 | 174,987 | 212,416 | 336,663 | 459,196 |
| checkerboard: T₀₀ (Li 17.486) | 21.079 | 18.581 | 17.933 | 17.655 | 17.654 | 17.571 |
| checkerboard: largest other \|T − Li\| (points) | 0.433 | 0.443 | 0.056 | 0.041 | 0.025 | 0.022 |
| checkerboard: R + T − 1 | +2.6e-2 | +8.4e-3 | +3.0e-3 | +4.9e-4 | +5.4e-4 | +4.5e-5 |
| checkerboard: unknowns, time | 64,182, 3 s | 96,108, 5 s | 268,011, 22 s | 429,152, 44 s | 564,606, 69 s | 770,368, 134 s |

- Order 3 is what converges: on medium and fine it brings the grating 20 to 60 times closer than order 2 (the film
  4 to 8 times, the checkerboard's balance 6 to 12 times), and order 2 on the fine mesh is no better than order 3 on
  medium, with 15 to 60% more unknowns.
- The film lit from the glass at 40° (75° in the air) stops at 1e-3 in the balance from medium, order 3 on: the
  PML's reflection of that steep wave, not the mesh. The other three incidences reach 2e-4.
- The grating's TE converges to Granet's numbers with the labels exchanged as closely as TM to his labelled ones
  (6e-6): the swap below is not a near miss.
- The checkerboard's orders that symmetry makes equal agree within 0.003 points on the fine mesh, order 3.

17 December 2026, office desktop, 4 threads; the
cases of `metasurface/run_metasurface_check.py` by hand, the grating with a 0.1 µm slice (the script takes the
default, 0.015 µm) (`tests/test_periodic.py` holds the film at smoke, order 3):

**The film: exact.** A film n = 2, 0.3 µm thick, on glass (n = 1.5) under air, drawn as an inclusion that fills its
layer in a 0.6 × 0.5 µm cell, λ = 1 µm; the background then has the film too (it is the stack's), so the scattered
field must vanish; what it is not is the mesh's error. Against `Stack.field` (layers.py, itself against Fresnel to
1e-12 and conserving energy to 1e-12 through four layers, tests/test_periodic.py):

| incidence | smoke, order 2: dR, R + T − 1 | smoke, order 3 | medium, order 2 |
| --- | --- | --- | --- |
| normal, s, from above | 8.1e-3, −2.0e-4 | 2.3e-3, −4.3e-4 | 3.5e-3, −5.4e-4 |
| 40°, s, from the glass (75° in the air) | 1.8e-2, 3.9e-2 | −4.1e-4, 1.3e-3 | 3.3e-3, 7.7e-3 |
| 40°, p, from the glass | 7.5e-3, 7.6e-2 | 9.0e-4, 9.7e-4 | 2.4e-3, 1.3e-2 |
| 60°, p, from above | 2.7e-3, −6.4e-3 | 5.7e-4, 1.8e-5 | 1.3e-3, −1.8e-3 |

- The PML's default thickness is one vacuum wavelength: at half a wavelength (smoke, order 2) the wave leaving into
  the air at 75° came back from the PML, 5.5e-2 in R and 7e-2 in the balance; at a full wavelength the error is the
  mesh's (order 3 removes it). A stronger stretching (3i) was worse at smoke.
- So at order 2 on smoke the energy balance is the check to read: it is off by as much as R itself.

**The metallic lamellar grating: TM to 2e-5; Granet's TE labels are swapped.** Period, depth and wavelength 1 µm, fill
0.5, ε = (0.22 + 6.71i)² in the ridges and the substrate, θ = 30° (the −1 order goes back along the incident wave), as
a 1D grating (a 0.1 µm slice along the grooves). The metal substrate takes no orders, so only R₀ + R₋₁ + A = 1 is a
check, with A what the cell absorbs above the PML.

| | R₀ TM | R₋₁ TM | R₀ TE | R₋₁ TE |
| --- | --- | --- | --- | --- |
| Li & Haggans 1993 (modal method, Table 1, N = 121; TE from their Fig. 2) | 0.84843 | 0.10162 | about 0.13 | about 0.74 |
| Granet 1999 Table 1 (converged) | 0.8484781 | 0.1015545 | "R₋₁" 0.1317092 | "R₀" 0.7342789 |
| RCWA written here (TE only; N = 241 harmonics) | | | 0.131685 | 0.734301 |
| smoke, order 2 | 0.849347 | 0.101435 | 0.129774 | 0.736828 |
| smoke, order 3 | 0.848461 | 0.101569 | 0.130997 | 0.734878 |
| medium, order 2 | 0.849419 | 0.101859 | 0.130787 | 0.736707 |
| medium, order 3 | 0.848295 | 0.101697 | 0.131558 | 0.734367 |

- **Granet's Table 1 has the TE columns' labels the other way round.** Li & Haggans, who set this case up, read the
  TE efficiencies off Moharam's figure as about 74% for the −1 order and 13% for the zeroth (p. 1185); a classical TE
  RCWA written for this check (scratch, not kept) converges to 0.13169 and
  0.73430 for R₀ and R₋₁; and this solver gives the same at every mesh. Granet's values are those two with the labels
  exchanged. Demésy et al.'s FEM chapter ([arXiv:1302.1032](https://arxiv.org/abs/1302.1032), Table 5.1) quotes
  Granet's labels.
- The grooves are λ/2 wide, the cutoff of the TE mode between two metal walls, so the TE split between R₀ and R₋₁
  hangs on how well the walls (skin depth 24 nm) are resolved: it converges more slowly than TM.
- TM at medium, order 3 came out 10 times further off than at smoke, order 3 (1.8e-4 against 1.7e-5) with this
  0.1 µm slice; with the default slice the workstation's run converges steadily, to 3e-6 on the fine mesh. The smoke value
  was the lucky one.
- The slice along the grooves changes R₀ by up to 3e-3 at smoke, order 2 (0.015, 0.05 and 0.1 µm): a different mesh,
  not different physics.

**Li 1997's checkerboard.** Squares of ε 2.25 and 1, 1.25 λ wide and λ thick, lit at normal incidence from the
ε = 2.25 side, E along a side of the squares, as Li's unit cell B (the diagonal cell, 5√2/4 λ square, one square as
a diamond); the nine orders transmitted into ε = 1 against his Table 1 (FMM, truncation 441), in %:

| order | Li | smoke, order 2 | smoke, order 3 | medium, order 2 |
| --- | --- | --- | --- | --- |
| the diagonal pair across E | 4.308 | 3.975, 3.975 | 3.942, 4.251 | 4.296, 4.281 |
| the diagonal pair along E | 6.196 | 5.673, 5.694 | 6.002, 5.859 | 6.190, 6.196 |
| (±1, 0), (0, ±1) | 12.860 | 12.88 to 13.26 | 12.65 to 13.34 | 12.804 to 12.893 |
| (0, 0) | 17.486 | 20.966 | 18.608 | 17.933 |
| R + T − 1 | | +2.5e-2 | +8.4e-3 | +3.0e-3 |
| unknowns, time | | 64,182, 4 s | 96,108, 9 s | 268,011, 89 s |

- Which diagonal pair is 4.308 and which 6.196 depends only on which side of the squares E lies along, which Li does
  not fix beyond "parallel to one side": here the pair along E is the stronger one, and with E along (1, −1) in this
  cell the labels are Li's (the smoke runs had E along (1, 1)).
- Pairs that symmetry makes equal differ by up to 0.7 points at smoke and 0.09 at medium: the unstructured mesh.
- T₀₀ converges from above, 20.97, 18.61, 17.93; Demésy et al.'s FEM had 17.577 (Table 5.4 of their chapter).
