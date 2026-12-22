# Inverse design

Part of the [validation record](../../VALIDATION.md), which has the summary, what is open and the contents.

The code of `phofo_sim.design`: general tools for designing a 2D elastic structure on pixels. No optimized device is
part of this record; what follows checks the code. The tests named run on the desktop in seconds.

## The pixel model and its gradients

**Result.** The gradients agree with central finite differences, and a cantilever strip on pixels with beam theory.

**13 November 2026.** Office desktop, MKL PARDISO, 4 threads. `tests/test_design.py`, 5 nm pixels:

- **Gradients**: the derivative of an eigenvalue agrees with central differences within 1e-5, that of a functional of a
  mode (through the adjoint) within 1e-4, those of the connectivity and of the geometric length scale within 1e-5 and
  1e-4.
- **A cantilever strip** (1 × 0.1 µm, 25 nm pixels) has 0.993 times the Euler-Bernoulli frequency, and the plane
  stiffness of cubic silicon is the one derived by hand, in plane stress and plane strain.
- **The filter**: the rows of its weights sum to 1, a mirror plane gives the filtered field of the mirrored design, and
  the solid beyond a wall counts the same in every row along the wall.
- **Thresholds**: a minimum of 25 nm for solid and 50 nm for holes gives a filter radius of 59.0 nm and thresholds
  0.547 and 0.300, and the widths computed back from those are the ones asked for.
- **The adjoint solve.** The bordered matrix [[K - λM, Mq], [qᵀM, 0]], factorized by `ps.solvers.factorize` (PARDISO
  type 6 without weighted matching, as for every symmetric matrix), missed the solve residual 1e-8 in 17 of 90
  factorizations on pixel models of 14,731 unknowns, three of them by far: 3e-5, 9.5e-3 and 0.29. `ModeAdjoint`
  therefore uses Nelson's method ([AIAA J. 14, 1201 (1976)](https://doi.org/10.2514/3.7211): K - λM without the row and
  column of the largest component of q, then made M-orthogonal to q): 3 of 90 above 1e-8, the worst 1.3e-6, and with up
  to two steps of iterative refinement per solve none.

## The optimizers

**Result.** MMA (the method of moving asymptotes, Svanberg, [IJNME 24, 359
(1987)](https://doi.org/10.1002/nme.1620240207)) and its globally convergent version GCMMA (Svanberg, [SIAM J. Optim.
12, 555 (2002)](https://doi.org/10.1137/S1052623499362822)) reach the optimum of Svanberg's toy problem (from his 2007
notes "MMA and GCMMA - two methods for nonlinear optimization") to 2e-4.

**13 and 14 November 2026.** `tests/test_design.py`: both on the toy problem, and on Rosenbrock's valley GCMMA only
goes downhill where MMA oscillates. With the adaptive move limit (`MMA(move_min=...)`, off by default) each variable's
move limit shrinks by `move_shrink` (0.7) when its step turns back and grows by `move_grow` (1.1) while it keeps its
direction, between `move_min` and `move`: a variable pushed back and forth ends at `move_min`, one that keeps its
direction at `move`, and the toy problem still reaches its optimum to 2e-4.

## The gap rule on a connected centre line

**Result.** `fabrication_check` finds gaps on a connected centre line of the void: a pocket under an overhang no longer
reads as a gap, real slots stay gaps, and necks between pieces that nearly touch are found.

**24 November 2026.** Office desktop, 4 threads. `fabrication_check` now finds gaps on `centre_line`, a
distance-ordered homotopic thinning of the void ([Pudney 1998](https://doi.org/10.1006/cviu.1998.0680)) anchored at the 3x3 maxima of the distance d. Before, the
centre line was those maxima alone. The rule along the line:

- narrow pixels have width 2d - 1 below min_void;
- a narrow stretch that joins the wider line at two places or more, or at none, is a gap whatever its walls;
- in a dead end, the pixels where d grows by less than 0.26 k within k = min_void / 2 along the line are a gap,
  if the dead end is at least as deep as they are wide (measured to where the void is min_void wide).

**Test patterns** (`tests/test_design.py::test_fabrication_check_on_test_patterns`, 5 nm pixels, 50 nm rule):

| pattern | old | new |
| --- | --- | --- |
| pocket 40 nm wide, 10 deep, under a 10 nm overhang (the case to fix) | gap, 94% of it | none |
| pocket 45 wide, 15 / 20 / 25 / 30 / 45 deep | gap, gap, gap, gap, gap | none, none, none, gap, gap |
| trench 40 wide, 20 / 30 / 40 / 60 / 100 deep | none, gap, gap, gap, gap | none, gap, gap, gap, gap |
| slot 40 or 45 nm with walls jogging a pixel (six random ones) | 94-100% of it | all of it |
| neck of 20, 30, 40 nm between discs of radius 30 or 60 nm | gap | gap |
| 20 nm hole, 60 nm hole, 60° wedge tip, 40 nm slot | gap, none, none, gap | the same |

Not in the test: holes 40 × 40, 45 × 45 and 30 × 60 nm are gaps under both. The dead-end depth runs to where the
void is min_void wide, a little past the mouth, so a pocket counts from 2/3 to 3/4 of its width deep. The narrowest
point of a neck is a saddle of d, never a 3x3 maximum, so the old rule saw only the necks that pixel noise gave a
maximum.

**Speed**: 50 ms per check against 37 ms (91 × 80 pixels of 2.5 nm, mirrored to 224 × 202 with the padding), desktop.

Not changed: the width is 2d - 1 pixels at the line pixel, so a gap an even number of pixels wide reads a pixel
narrow. A 50 nm slot on 5 nm pixels reads 45 nm and fails, under both rules.

## Necks into narrow pockets

**Result.** A neck between a narrow pocket and the rest of the void is now a gap where the old rule read the neck as a
wedge.

**26 November 2026.** Office desktop, 4 threads. `_gap_line` adds a rule for dead ends (`_necks`): a pixel of a
dead-end stretch is gap where the void behind it, farther from the way out along the line, is wider by more than 0.1
min_void (in d, at least a pixel). A neck between two pieces of wider void was already a gap whatever its walls; a
keyhole is the same neck with a pocket behind it that is narrower than min_void too, so the neck joined no wider line
on its far side. Its walls diverge fast (a convex corner against a wall or a mirror plane), so the parallel-walls test
read it as the tip of a wedge.

**Test pattern** (`tests/test_design.py::test_fabrication_check_on_test_patterns`, 5 nm pixels): a pocket 30 nm
wide between a wall and a disc of radius 20 nm, closed above, open through a 10 nm neck under the disc. Before: 83%
of the neck flagged, narrowest gap 15 nm. Now: all of it, 5 nm. With a disc of radius 40 nm (walls nearly parallel
at the neck) both rules flag all of it; the other patterns are unchanged.

**Speed**: 44 ms per check against 42 ms (2.5 nm pixels), desktop.

**The pixels and the threshold.** On 5 nm pixels the stairs of a wedge's sides can read as parallel, so a notch that is
a wedge on 2.5 or 1 nm pixels can be flagged: draw a smooth outline on 2.5 nm pixels for the check. And a pocket whose
walls are about 15° from its axis, the rule's 0.26 (29°), flips between gap and none as the outline moves by a pixel,
either way. That is the threshold of the rule, not an error in it.

## The outline of a pixel design

**Result.** `phofo_sim.design.outline` turns a pixel design back into smooth splines within 1 nm of a shape known
exactly, on 5 nm pixels.

**14 November 2026.** Office desktop. `tests/test_design_outline.py` (1 s): a 70 nm disc with a 50 nm tether to a wall,
10 nm concave fillets, a 16 nm hole and a floating island. The splines are within 1 nm of the exact outline, the hole is
kept and the island dropped, a ±5 nm etch moves the disc's and the tether's edges by 5 ± 1 nm, and the cut OCC face has
the Shapely area. Small holes come back slightly small: the 16 nm hole by 0.35 nm in radius on 5 nm pixels, 0.15 nm on
2.5 nm. Silicon on the wall that is not joined to the rest is kept, also in its mirror images. OCC's cut of a spline
face sometimes gives the wrong area in every order of the cuts; `Outline.face` checks the area and then tries other
point spacings.
