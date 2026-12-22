# Weaver 2024 transducer: the geometry phofo_sim builds, against the papers

A visual review of `phofo_sim.benchmarks.weaver2024` (`beam()`, `block_parts()`, `taper()` / `hole_list()` and the
module constants), made on 16 December 2026. Every parameter is set beside the paper's table, figure or text it comes
from. The results of the solves belong to VALIDATION.md, "Weaver 2024: the LiNbO3 block on MoRe".

The pictures are not in the repository: `figures/*.png` are written by `geometry_figures.py` and `taper_fits.py`,
and `paper/*.png` are the crops of the papers' panels that `paper_panels.py` makes from the PDFs you give it. Below
they are named by file; run the scripts to see them. The readings (`paper/measured.json`) and the model's numbers
(`figures/model_numbers.json`) are included.

**Changed after the first review (16 December 2026):**

- The beam's holes now follow Chan 2012's taper, fitted to the SEM: rows 16-21 and [Taper profile](#taper-profile).
- `FIRST_HOLE` is 0.13 µm from the base (row 19), there are 4 holes on the resonator side (row 10), and the
  tracks are 160 nm (row 8).
- `run_block` searches 3-6 GHz and `run_beam` 3.6-5.9 GHz.
- The block alone was solved at both signs of the 30°: [below](#the-block-alone-at-30-and-30).

The figures show the model as it is now. The numbers of the 3-step linear transition are in
[`figures/linear_taper/model_numbers.json`](figures/linear_taper/model_numbers.json). Since then the default angle is −30° (`weaver2024.ANGLE`), and
the MoRe on the walls is 15 nm (`WALL_METAL`, fitted to the block's frequency; the tracks stay 45 nm). Still open:
the Si thickness.

Sources:

- **Weaver et al.**, Nat. Nanotechnol. 19, 166 (2024), doi 10.1038/s41565-023-01515-y: main text and SI (the
  printed SI page is the PDF page − 1).
- **van Thiel et al.**, Nat. Phys. 21, 401 (2025), doi 10.1038/s41567-024-02742-3: Fig. 1a, an SEM of a sister
  transducer. It may differ from Weaver's device.

How the figures were made:

- [`paper_panels.py`](paper_panels.py) renders the pages with pdftoppm, pulls the embedded rasters out with
  pdfimages, crops the panels into [`paper/`](paper), and writes its SEM readings to
  [`paper/measured.json`](paper/measured.json).
- [`geometry_figures.py`](geometry_figures.py) builds `weaver2024.beam()` (the default: angle −30°,
  `light_holes=4`, the smoke setting). It draws every outline from the OCC shape's own edges, projected or cut by a
  plane, and writes [`figures/`](figures). Its numbers are in
  [`figures/model_numbers.json`](figures/model_numbers.json).
- [`readings.py`](readings.py) turns the hole readings of `measured.json` into profiles about each figure's centre
  hole, for `geometry_figures.py` and `taper_fits.py`.
- No mesh and no solve. To rerun, from the repository root in the phofo_sim environment with poppler on PATH:

  ```
  python -X utf8 validation/piezo_devices/weaver_geometry/paper_panels.py --weaver <main text>.pdf --weaver-si <SI>.pdf --van-thiel <van Thiel>.pdf
  python -X utf8 validation/piezo_devices/weaver_geometry/geometry_figures.py
  python -X utf8 validation/piezo_devices/weaver_geometry/taper_fits.py
  ```

Scales used for the readings:

| Panel | nm/px | From |
| --- | --- | --- |
| Weaver Fig. 1i | 4.17 | its 1 µm bar, 240 px at 600 dpi. The SEM raster under it is 8.3 nm/px |
| Weaver Fig. 1h | 31.8 | its 10 µm bar (raster 63.7 nm/px) |
| Weaver Fig. 1d, 1e | 18.3 and 5.25 | no bar. Scaled so that the beam's width in the drawing is Table S1's 530 nm (±1 px) |
| van Thiel Fig. 1a | 24.2 | the raw SEM image in the PDF, with the instrument's own 10 µm data bar (11 ticks, 41.25 px apart) |

## The model

`figures/top_view.png`: top view of the whole beam.

*The whole beam from the resonator-side clamp to the far clamp, y stretched 4×. Shaded: the light region (air,
light blue) and the optical PML (grey). Hatched: the clamped ends.*

`figures/block.png`: the block region.

*(a) Top view at true aspect of the tracks, the block and the first waveguide holes. (b) Section through the
block's middle: LiNbO3 trapezoid with 75° walls, MoRe films 15 nm thick normal to the wall (15.5 nm across), Si
530 × 220. (c), (d) Long sections at y = 0 and through a track (45 nm thick).*

`figures/hole_profile.png`: hole spacing and size against hole index.

*Spacing to the next hole inward, and the hole axes, against the index from the cavity centre. Model (black),
van Thiel's SEM (blue), Weaver's own simulated geometry in Fig. 1d (red; pink is rescaled so its outer period is
490), and Fig. 1i's first waveguide hole (green).*

## Side by side with the papers, at the same scale

`figures/compare_cavity.png`: the cavity in Fig. 1d, the model and van Thiel's SEM.

*The cavity's holes. Top: Weaver Fig. 1d, their simulated optical mode with the hole outlines. Middle: the model.
Bottom: van Thiel's raw SEM. All three share one x axis in µm, centred on the cavity's centre hole. Spacings are in
nm.*

`figures/compare_block_sems.png`: the block in Figs. 1i, 1e and 1h against the model.

*The beam runs down the page, as in the paper. Each pair has the same scale:*

- *Fig. 1i and the model, aligned at the block's top face.*
- *Fig. 1e (their simulated block) and the model, aligned at the block's base.*
- *Fig. 1h and the model, aligned at the block's centre. The yellow line is the model's far clamp.*

*The Fig. 1 device has a 506 nm block; the model's is 580 nm (Table S1).*

## The parameters

Key:

- **ok**: the source supports the value.
- **~**: supported loosely, or only by reading a figure.
- **guess**: no source; the model's own choice.
- **⚠**: the model and a paper or SEM disagree, or a guess that matters.

Paper page numbers are journal pages (main text 166-172). "SI p. n" is the printed SI page. The readings of this review are
in `paper/measured.json`.

| # | Parameter | Model | Source | Support |
| --- | --- | --- | --- | --- |
| 1 | Si thickness | `SI_THICKNESS` 220 nm | Table S1 (SI p. 2); SI §II says 220 nm SOI from NGK. No cross-section of these devices is published. | ⚠ The paper is explicit, but the model's cavity then rings at 179 THz against the measured 193.087 THz (Table S2). In-plane SEM readings agree with Table S1 to 2-4 %, so the gap points at the thickness: about 166 nm with the SEM taper and the 20 K index (VALIDATION.md, "Weaver 2024", our own solves, not a paper value). Not settled. |
| 2 | Si beam width | `SI_WIDTH` 530 nm | Table S1 | ok. van Thiel: 541 ± 6 nm between holes. Fig. 1i: ≤ 508 nm, but that panel also reads the 490 nm period as about 465, so its bar reads about 4 % small. |
| 3 | LiNbO3 thickness | `LN_THICKNESS` 320 nm | Table S1; SI §II | ok |
| 4 | Block base, length × width | `BLOCK` 1200 × 580 nm | Table S1. The SI says the Fig. 1 device's block is narrower (506 nm). | ok for the measured device, by our reading of the SI. The Fig. 1 SEMs show the 506 nm device. Fig. 1i's top face, 1025 × 329 nm, is what 1200 × 506 with 75° walls gives (1028 × 334). Fig. 1e (their model) reads 1134 × 591 by the beam's width; the length is perhaps foreshortened. |
| 5 | Sidewall angle | `SIDEWALL` 75° on all four sides (86 nm inset) | Not stated; read off the figures | ~ Fig. 1i gives 74.6° across and 74.7° along (the top face against the base). Fig. 1e gives 76.5° across and 77.5° along. Both show sloped ends too, as modelled. |
| 6 | MoRe thickness | `METAL` 45 nm: the tracks on the Si. `WALL_METAL` 15 nm: the films normal to the walls (15.5 nm across), fitted so that the block alone at −30° rings at 5.043 GHz ([below](#the-block-alone-at-30-and-30)); before that 45 nm (46.6 across) | Table S1 and SI §II give 45 nm, deposited on flat ground. Main text p. 167 names the MoRe thickness on the block's sides as one source of the g_em discrepancy. | ⚠ guess on the walls: a 75° wall gets less than the nominal thickness. In Fig. 1i the magenta on the walls spans 40-55 nm (left) and about 88 nm (right) in projection, and its outer edge sits at the beam's edge. That fits a thin wall coating better than 45 nm normal, which would show 47 nm beyond the base. The SEM cannot settle it; the 15 nm is a fit, not a reading. |
| 7 | MoRe coverage | Films on both long walls, full height and full length (x 0-1.2 µm). Ends and top bare. Tracks end at the block's base. | Fig. 1i | ⚠ partly. Fig. 1i: magenta along both long walls and a bare top, as modelled. There the tracks run on and climb the walls. In the model the tracks (y ≤ 265 nm) and the films (base at y ≥ 290 nm, outside the Si edge) do not touch. They act as one conductor only because their faces are named alike. |
| 8 | Track width | `TRACK[0]` 160 nm, flush with each Si edge (210 nm gap, 11.5 nm clear of the holes) | Main text p. 167: a 160 nm wide nanowire. Table S1: 130. Fig. 1i: 150-167 and 175-188 nm. | ok since the change (until 16 Dec: 130). The 11.5 nm clearance costs the mesh almost nothing: a 2 µm test piece meshes to 22.0k elements with 130 nm tracks and 22.5k with 160. |
| 9 | Track length (resonator side) | `TRACK[1]` 2.30 µm to the clamp | Read off Fig. 1h (earlier readings, ±0.2 µm) | ~ The same-scale overlay with Fig. 1h agrees by eye. |
| 10 | Holes on the resonator side | 4 waveguide holes (490 nm, 320 × 187) between the tracks; on `block()`'s stub, the 3 that fit (2 + 1) | van Thiel: 4. Fig. 1i: 3 in its frame, 319-322 × 174-175 nm. Fig. 1e: one beside the block in their model. | ok since the change (until 16 Dec: none). |
| 11 | Si under the block | solid, 530 wide; the block overhangs it by 25 nm a side | guess | ~ Fig. 1e shows the beam's lines running under the block and the block wider than the beam (1.11×, as 580/530). No hole under the block. |
| 12 | Waveguide period | `WAVEGUIDE[0]` 490 nm | Table S1 | ok. van Thiel: 486-495 nm. |
| 13 | Waveguide hole, along × across | 320 × 187 nm | Table S1 (major axis along the beam, as in every SEM) | ok. Fig. 1i: 315-322 × 174-176 nm (±10 nm). van Thiel's moments (±25 nm) are too coarse for sizes. |
| 14 | Defect period | `DEFECT[0]` 372 nm | Table S1 | ok. van Thiel: 367 and 374 nm either side of the centre. Fig. 1d: 361 nm by the beam scale, 370 nm rescaled. |
| 15 | Defect hole | 188 × 181 nm | Table S1 | ok. Fig. 1d: 183 × 183 nm (18 nm px). |
| 16 | Defect cells | the centre cell 368 nm, first spacing 371 nm, then graded at once (Chan taper) | Table S1's 372 is the first spacing; the centre cell fitted | ok since the change. Until 16 Dec the model had the centre hole plus 2 holes a side at 372 nm; the SEM and Fig. 1d grade at once (second spacing 384-385 and 380 nm). |
| 17 | Transition | **Chan 2012's smoothstep** (`TAPER`: 7 tapering holes, η = 1.0). Spacings from the centre: 371, 383, 404, 429, 454, 475, 487, then 490. Hole sizes by Chan's rule from 188 × 181 to 320 × 187. | The SI adapts the nanobeam from Chan 2012; fitted to Fig. 1d and van Thiel's SEM ([Taper profile](#taper-profile)) | ok: rms 2.5 nm (van Thiel: 371, 385, 406, 428, 451, 475, 488) and 2.7 nm (Fig. 1d, rescaled). Until 16 Dec: 3 linear steps (372, 372, 401.5, 431, 460.5, 490), rms 7.5-7.8 nm. The hole sizes follow Chan's rule, checked only against Fig. 1d's 18 nm pixels. |
| 18 | Holes a side, block to cavity | 14 (7 tapering + 7 at 490) | van Thiel's SEM | ok since the change (until 16 Dec: 15). Fig. 1h is too coarse to count. Weaver's own device may differ from van Thiel's by a hole. |
| 19 | First hole after the block | `FIRST_HOLE` 130 nm from the block's base, on both sides | Fig. 1e (their model): 131 and 135 nm. Fig. 1i: 131 on the cavity side, 170 on the resonator side. | ok since the change (until 16 Dec: 210, read from the top face). |
| 20 | Block end to cavity centre | 6.563 µm (`block_to_cavity` 7.763 − 1.2): rows 17-19 | van Thiel: 6.60 µm from the orange's end, or about 6.51 from the base if the orange is the top face | ok (7.147 µm until 16 Dec). |
| 21 | Cavity centre to far clamp | `cavity_to_shield` 6.8 µm | Read off Fig. 1h (earlier readings) | ~ van Thiel: 7.00 µm. Block end to shield: 13.89 µm in Fig. 1h (±0.1), 13.6 in van Thiel, 13.36 in the model. The last far hole (6.433 ± 0.16) ends 0.21 µm before the clamp. |
| 22 | Crystal cut and the 30° | X-cut; `angle` +30 means crystal Z at 30° from +x toward +y, with crystal +X along +z (`cut("x", angle − 90)`) | p. 167: the device's long axis at 30° from crystal Z, chosen to maximise the electromechanical coupling. The sense is not given. | ⚠ **+30° is very likely the wrong sense** ([below](#the-block-alone-at-30-and-30)): across the block, e_yyy is 1.5 C/m² at +30° and 4.7 at −30°, and the block's strongest k² is 0.0145 against 0.097. The default is now −30° (`weaver2024.ANGLE`). |
| 23 | Si crystal direction | [100] along the beam (`Silicon(orientation=0)`) | not stated in either paper; Chan 2012's assumption | guess (not a dimension). Moves the OMC's breathing mode by 3 %. |
| 24 | Optical coupler | not modelled | Table S1: coupler beam 530, coupler-cavity separation 900, coupler hole spacing 490 | ~ A deliberate omission. The coupler sets κ_e, not the frequencies. It is visible below the beam in van Thiel's SEM and in Fig. 1h. |
| 25 | Light region and PML | air 0.75 µm out to ±5.208 µm, then a 0.5 µm cylindrical PML to ±5.708 µm (4 waveguide holes past the taper; 5 at "full") | model choice | n/a. The block, the tracks and the outer beam carry only the mechanics and the potential. |
| 26 | Ends | both beam ends and the tracks' ends clamped | model choice. Fig. 1h shows the beam ending in shields of cross-shaped holes. | n/a |

### Open points in short

- **Taper (rows 16-18), done.** Table S1 gives no transition. The SI adapts the nanobeam from Chan 2012 and
  Gröblacher 2013, and Chan 2012's smoothstep fits both the SEM and Fig. 1d to their noise. The model now uses it,
  with 14 holes a side, and the cavity sits 6.64 µm from the block (van Thiel: 6.6).
- **Holes on the resonator side (row 10), done:** 4, as in van Thiel's SEM.
- **Si thickness (row 1).** 220 nm is stated twice and contradicted by nothing in the papers. Only our optics
  (179 against 193.1 THz) asks for about 166 nm. No figure can measure it: every panel is a top view.
- **Sidewall angle (row 5).** 75° fits Fig. 1i and 1e to ±2°.
- **MoRe coverage (rows 6-8).**
  - The film thickness on the walls is a guess, and the authors name it as uncertain.
  - The tracks are now 160 nm (done).
  - The model's tracks and films do not touch; electrically they are one conductor by their face names.
- **Sign of the 30° (row 22).** Not given in the paper, but +30° in our convention couples about 7 times more
  weakly than −30°. Since they chose the angle for the coupling, −30° is very likely theirs, and it is now the
  default (`weaver2024.ANGLE`). See below.
- **`FIRST_HOLE` (row 19), done:** 0.13 µm from the base on both sides.

## Taper profile

Weaver's SI says the nanobeam and coupler geometry are adapted from its refs. [1] and [2]:

- [1] Chan et al., APL 101, 081115 (2012), the optimized OMC with an acoustic shield. The SI also cites it for the
  g0 method.
- [2] Gröblacher et al., APL 103, 181104 (2013), on fibre coupling to the same Si OMC.

Chan 2012 gives its taper only as a plot (Fig. 2a). phofo_sim reconstructs it as a cubic smoothstep
(`geom.nanobeam_designs.chan_holes`, BENCHMARK_DATA.md, "Defect tapers"): `tapering_holes` = 8 and η = 1.08 fit that
plot to 1.9 nm.

[`taper_fits.py`](taper_fits.py) fits four profile families to the spacings outward from the centre hole, with the
mirror period fixed at 490 nm:

`figures/taper_fits.png`: the fits. Their errors:

| Profile | van Thiel SEM: rms, parameters | Weaver Fig. 1d: rms, parameters |
| --- | --- | --- |
| linear, as until 16 Dec (2 defect + 3 steps) | 7.8 nm | 7.5 nm |
| linear | 3.5 nm (a_d 367.6, 1 defect spacing, 5 steps) | 4.4 nm (same) |
| **Chan smoothstep** | **2.5 nm (cavity_period 367.0, M = 7, η = 0.9)** | **2.7 nm (368.4, M = 7, η = 1.0)** |
| quadratic, flat from n | 5.5 nm (a_d 379.1, n = 5.75) | 6.0 nm |
| Gaussian (Kersul/Chen) | 5.4 nm (a_d 377.9, n = 6.5) | 5.8 nm |

The fit supports the Chan taper:

- Both the SEM and their own simulated geometry follow Chan's smoothstep with 7 tapering holes and η ≈ 1, to within
  the reading noise (2-3 nm). A quadratic or Gaussian profile does worse.
- With these parameters the first spacing comes out at 371-372 nm, Table S1's "defect lattice constant". The centre
  cell's own period is 367-368 nm.
- Then 7 holes at 490 make van Thiel's 14 a side.

The model now uses it: `weaver2024.taper()` is `ChanDesign(period=0.490, cavity_period=0.368, tapering_holes=7,
eta=1.0, total_holes=14)`. Jointly, η = 1.0 with 368 nm fits both datasets to 2.5 and 2.7 nm; η = 0.9 or 1.08, or
a centre cell 1-2 nm off, costs ≤ 0.5 nm. Its holes grade from 188 × 181 to 320 × 187 nm by Chan's rule: area
linear in a, log aspect linear in log a. The hole sizes were not fitted, since only Fig. 1d (18 nm px) resolves
them.

`beam()` follows:

- The light region now reaches 4 waveguide holes past the taper at smoke (x_pml 5.208 µm, as before) and 5 at
  full.
- `beam()` refuses a light region whose PML would reach within 0.1 µm of the block or the far shield. The block is
  now 1.6 µm closer to the cavity.

## The block alone at +30° and −30°

`weaver2024.run_block("smoke")` on the office desktop (16 December 2026, 31,871 elements, 97 s for both): the block on
its stub with films and tracks, [100] Si. Every shorted mode in 3.2-6.4 GHz is listed with its k² across the two
films:

| | +30° (then the model's default) | −30° |
| --- | --- | --- |
| e_y,yy across the block (C/m², `lithium_niobate(angle).piezoelectric`) | 1.53 | −4.67 |
| strongest k² anywhere | 0.0145 at 4.265 GHz; 0.0104 at 3.644 | **0.097 at 3.788 GHz; 0.092 at 4.315** |
| what `run_block` reports (largest k² in 4.5-5.5 GHz) | 4.640 GHz, k² 0.0028 | 4.990 GHz, k² 0.0011 |
| C_block | 0.364 fF | 0.364 fF |

- **The sense of the 30°.** In our convention, +30° puts the field across the block near a zero of the coupling,
  and −30° near its peak. That is the same asymmetry the Sarabalis 2020 benchmark shows (k² peaks near θx = −30°
  and nearly vanishes at +20° to +30°). Mapped through `cut("x", ·)`, the across-block direction is θx = +30° for
  our +30° and θx = −30° for our −30°. Weaver chose the angle to maximise the coupling (p. 167, Kuznetsova 2001),
  so theirs is very likely our −30°.
- **The 4.99 GHz quoted for −30° (VALIDATION.md) is not the block's mode.** It is a weakly coupled stub mode (k²
  0.001) that the 4.5-5.5 GHz window picks. At −30° the strongly coupled block modes sit at 3.79 and 4.32 GHz,
  14-25 % below the measured 5.043. `run_block`'s window needs widening before its frequency means anything.
- **Rerun with the checked geometry** (tracks 160 nm, the stub's 3 waveguide holes, search over 3-6 GHz; 37,784
  elements, 174 s):

  | | +30° | −30° |
  | --- | --- | --- |
  | largest k² | 0.019 at 3.566 GHz | 0.060 at 4.180 GHz |
  | next | 0.0096 at 4.170; 0.0089 at 3.137 | 0.057 at 3.721; 0.042 at 4.284 |

  The stub's holes spread the block's coupling over several stub modes, so the block alone no longer shows one
  clear mode. −30° still couples about 3 times more, and its modes still sit 15-26 % below 5.043 GHz. The whole
  beam is the test that counts.
- **The whole beam with this geometry** (a workstation, smoke, 3.6-5.9 GHz, 149 modes; VALIDATION.md):

  | | +30° | −30° |
  | --- | --- | --- |
  | largest g0/2π | 743 kHz at 5.408 GHz, k² 1.2e-6 | 759 kHz at 5.403 GHz, k² 9.6e-5 |
  | largest k² | 0.012 at 3.764 GHz, g0 0.1 kHz | 0.050 at 3.733 GHz, g0 0.2 kHz |

  The cavity's mode sits 7 % above 5.043 GHz with g0 40 % above 530 kHz, and the block's coupled modes 1.0-1.7
  GHz below it: no mode carries both, at either sign.
- **The MoRe on the walls, tried** (block alone, −30°, smoke; walls and tracks together): the largest-k² mode is at
  4.18 GHz with 45 nm, 4.89 with 20, 5.04 with 15, 5.16 with 10, and 5.84 with 45 nm made massless. The film's
  mass is what holds the block down; 15 nm on the walls puts it at Weaver's 5.043 GHz. VALIDATION.md has the table.
- **The whole beam with 15 nm on the walls, −30°** (a workstation, 17 December 2026, smoke, 145 modes; VALIDATION.md):
  the largest g0 is 678 kHz at 5.400 GHz (k² 2.2e-4), the largest k² 0.056 at 5.066 GHz (g0 8.2 kHz). The gap
  between the cavity's and the block's modes shrank from 1.0-1.7 GHz to 0.33 GHz, and modes at 5.14-5.44 GHz now
  carry both (5.443 GHz: 310 kHz, k² 0.0038; 5.140 GHz: 117 kHz, k² 0.0049). It fails on frequency only (+7.1 %):
  the cavity's mode is now the one that is off.
- **What could lift them: the MoRe on the walls.** MoRe is 13,141 kg/m³ against LiNbO3's 4,636. Two 45 nm films on
  the 75° walls carry 53 % of the block's mass, at the antinodes of a width mode. The SEM suggests thinner wall
  coverage (row 6), and the authors name that thickness as uncertain. Tried since: the two items above.

## Paper panels

Cropped by `paper_panels.py` from the PDFs (not in the repository).

Weaver SI Table S1, the design values (SI p. 2):

`paper/weaver_si_tableS1.png`: Table S1.

Weaver SI Table S2, measured values including the 193.087 THz optical frequency (SI p. 4):

`paper/weaver_si_tableS2.png`: Table S2.

Weaver Fig. 1b-e, simulated fields (p. 168):

`paper/weaver_fig1b-e.png`: Fig. 1b-e.

- (c) the mechanical mode;
- (d) the optical mode, with the hole outlines used above;
- (e) the block's potential, a wireframe with sloped walls and a hole on each side.

Weaver Fig. 1f-i, SEMs of a device from the same run with a 506 nm block (p. 168):

`paper/weaver_fig1f-i.png`: Fig. 1f-i.

van Thiel Fig. 1a, the raw SEM embedded in the PDF, with its 10 µm data bar (the 600 dpi panel crops are in
`paper/`):

`paper/vanthiel_fig1a_raw.png`: van Thiel Fig. 1a.

Earlier readings checked here:

- The 4.17 and 31.8 nm/px scales: reproduced.
- The 75° walls: reproduced.
- The track length of 2.3 µm: not re-measured.
- The 6.8 µm block-to-cavity distance: van Thiel gives 6.6.
- The first hole at 0.21 µm: measured from the top face, not the base.
- The hole count of 11-12 + 3 + 5: van Thiel gives 14 a side.
