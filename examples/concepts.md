# Concepts

This page explains terms that the notebooks use but do not define. Each section names a notebook where the idea
comes up in practice.

## Units

Lengths are in **µm**, frequencies in **Hz** (not rad/s), and material constants in SI units. A frequency is `f`,
so a mode at 5.1 GHz is `5.1e9`. g0 is in Hz as well (g0/2π in the papers' notation), printed in kHz.

## Structure and Model

A **Structure** is everything known before meshing: the geometry, the regions and their materials, the mirror
planes, the lattice of a periodic cell, the critical dimensions (features) and the nominal frequencies. A
**Model** is one mesh of it. One structure gives many models (smoke and medium, uniform and graded), and every
result keeps the model it was computed on, with its mesh report. The solvers accept any Model, whichever builder
made it (notebook 5).

## Mirror planes and symmetry classes

A mirror plane cuts the model in half and keeps one **symmetry class** of modes, either the modes whose field is its
own mirror image or the ones whose field changes sign. Each solve chooses a class for every mirror plane of the
model, by the condition on the plane:

| | on the plane | name |
| --- | --- | --- |
| optics | tangential E = 0 | `"pec"` |
| optics | tangential H = 0 | `"pmc"` |
| mechanics | normal displacement = 0 (the plane does not move across itself) | `"symmetric"` |
| mechanics | tangential displacement = 0 | `"antisymmetric"` |

The fundamental TE-like mode of a nanobeam is `{"x": "pec", "y": "pec", "z": "pmc"}`; its breathing mode is
symmetric about all three planes (notebook 2). For two beams with the mirror plane in the gap between them, the
class picks the supermode of the pair: `"pec"` the bonding optical mode, `"symmetric"` the beams moving as mirror
images (`devices/zipper.ipynb`).

Papers name classes in different ways ("even", "odd", "y-symmetric"), so compare them by the condition on the
plane, not by the word. `"even"` and `"odd"` are accepted too, as the parity of the vector field (even = PMC =
symmetric).

An octant model (three mirror planes) has 8 classes for each physics, and the modes of each class come from a
solve of their own. `model.structure.symmetry_classes("mechanics")` lists them.

## PML: the absorbing layer

The optical and mechanical modes of a cavity leak out of it, and that is what limits its Q. The model ends in a
**perfectly matched layer** (PML), a shell in which the waves are absorbed without reflection, and behind it a metal
wall (`outer`). The modes then have complex frequencies, and Q = Re f / (2 |Im f|).

* The PML must be **thick enough** and have **enough elements through it** (the `pml_layers` target), or the waves
  reflect and Q is wrong.
* A mode whose energy sits mostly **in the PML** is not a mode of the device but of the box around it: the `in PML`
  column of a mode table says how much, and `select(pml_share_max=...)` drops such modes.
* A slab that runs on beyond the model (a beam clamped far away, `continues="x"` in notebook 3) runs on through the
  PML (region `si_pml`), which then absorbs the mechanical and optical waves that leave along it.

Q depends on the PML much more than the frequency and g0 do, so a small model can give good f and g0 and a poor Q
(the table of `OPTICAL_HOLES` in `devices/zipper.ipynb`).

## Why the air is meshed

The optical field of a slab cavity is not confined to the silicon. Its evanescent tail reaches about a wavelength
into the air, and the leaked light travels through the air to the PML. The air is therefore part of the optical
problem, and its elements are sized for the optical wavelength like the silicon's (the points per wavelength in
`air` in the mesh report). The mechanics has no field in the air, so the air costs nothing there. Where only the
mechanical field reaches, beyond the optical domain, the air can be left out altogether (notebook 5, part 3).

## Reading the mesh report

`structure.mesh()` prints one each time (notebook 4 goes through it line by line):

* **features**: for the worst feature of each group, the elements across it (or around it, for a hole's outline)
  against the target. `LOW` comes with the call that raises the target; `NOT FOUND` means the probe line does not
  lie in its region, and the declaration is wrong.
* **points per wavelength**, per region and physics, at the nominal frequency. Each solve checks again at the
  frequency it found and warns when a region falls below the target.
* **quality**, and **folded** elements: curving the elements to the geometry can fold one over, and an integral
  over a folded element is wrong. Folded elements are straightened and counted.
* **convergence**: `unknown`, or what a `ps.convergence` study found for this structure and these settings.

When every target is met, the mesh is what the preset asks for. That can still be too coarse for a given number;
a convergence study checks that.

## Residuals

Every mode comes back with its **residual** |A x − λ M x| / |A x|, which measures how well the computed field and
frequency solve the discretized equations. 1e-14 to 1e-11 is normal; above 1e-6 the mode is reported as not
converged and dropped by `select()`. A small residual means the eigenproblem on this mesh was solved accurately. It
does not mean the mesh is fine enough; the mesh report and a convergence study answer that. `ps.load` recomputes
the residuals of saved modes on the rebuilt model, which is how a reloaded run is checked.

## g0 and its sign

g0 has two parts, the **moving boundary** (the walls of the silicon move, and with them the dielectric) and the
**photoelastic** effect (strain changes the refractive index). Each is computed for one optical and one
mechanical mode. A mode's field has an arbitrary sign (or phase), so g0 does too. The tables therefore give |g0|
and whether the two parts have the **same** or the **opposite sign**, which is physical and decides whether they
add up or cancel.

## Film stress, release and dilution

A deposited film carries a **film stress**, about 1 GPa of tension in silicon nitride. In SOI the device layer
carries only a few to tens of MPa; the buried oxide under it carries a few hundred MPa of compression, which reaches
the silicon through the oxide left under the supports after release. The film stress is a property of the material
here
(`Isotropic(..., film_stress=1.1e9)`). When a structure is etched free the stress redistributes, because nothing
can pull across a free edge, and a narrow beam keeps only σ (1 − ν) along its length. **Releasing** a model
(`mechanics.release(model)`, `film.release(sheet)`) computes that in one static solve, whose result is the
displacement of the structure and the stress it still carries.

That stress changes the mechanical modes, which you then solve for with
`mechanics.solve(model, prestress=released)`. Tension stiffens a mode the way it does a guitar string; compression
softens it, and where a frequency reaches zero the structure buckles (the solve then warns). The prestress must be
the released one, because the stress of the film itself is not in equilibrium on the etched structure and gives
frequencies that are simply wrong.

A mode under tension stores its energy in two ways: in bending or stretching the material, which a lossy material
dissipates, and against the static stress, which is lossless. The ratio is the **dissipation dilution**
D_Q = 1 + W_stress / W_material, and the mode's Q is D_Q times the intrinsic Q of the material. It is about 1 for
the GHz modes of a cavity, 10 for a short nitride string, and 10³ to 10⁶ for trampolines and spiderwebs. It is a
column of the mode table whenever a prestress is given.

## Thin films

A trampoline or a membrane is tens of nanometres thick and millimetres wide, far too thin for tetrahedra. Such a
film is modelled by its **outline** (`mechanics.film` (`phofo_sim.physics.mechanics.film`)), a two-dimensional mesh
with the thickness as a number, which is released in its plane and then solved for its out-of-plane modes as a
plate. The edges of the outline have the names the solids use: `outer` where the film is held, `free`, and
`sym_x`, `sym_y` on mirror lines.

Two points matter when you read its results. The frequencies are forgiving but the dilution is not, because it is
set by the few places where the film still bends (at a clamped edge, within a distance `sheet.boundary_layer()` of
it, and where a tether widens into a pad), and the mesh must be fine there. Also, a mode in which a narrow tether
only twists about its own axis is real but hardly diluted (D_Q of 2 to 6), and it shows up between the others.

## Selectors

A structure can offer measures of a mode for picking the right ones out of a solve: `defect_fraction` (the share in
the cavity), `envelope_order` (0 for the fundamental optical mode), `core_fraction`, `upper_fraction` (sliced
nanobeam). `modes.select(...)` takes a value, a range `(low, high)` or a function for each, besides `q_min`,
`window`, `pml_share_max` and `symmetry`.
