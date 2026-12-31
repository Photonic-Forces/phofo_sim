# Validation record

Measured results that the package's tolerances and defaults are based on. This page is the way in: the
[contents](#contents) lead to every section, the [summary](#summary) says where each benchmark stands, and
[Open](#open) lists what is still open. The computers and the words used throughout are under
[Computers and terms](#computers-and-terms). The sections themselves are in [validation/record](validation/record/),
one file per topic, grouped as the summary is. Each benchmark has one heading, which starts with its result; under it
come the runs behind it, newest first, each starting with a line giving the date, the computer and the command, so a
number can be rerun.

- **Finding a section.** The code and the other documents name a section by its heading: VALIDATION.md, "Mie sphere".
  Look it up in the contents, or search `validation/record` for the heading.
- **Adding or renaming a section.** Write it in its topic's file, then `python docs/validation.py` writes the contents
  again. `tests/test_validation_record.py` checks them, every link, and that each section named in the code exists.
- **Scripts** of the runs: [validation/](validation/README.md), one folder per study; its README lists them by
  section. Script and output names here and in the topic files are relative to it (`film/run_film_checks.py` is
  `validation/film/run_film_checks.py`); a run marked "not included" has no script there. The raw output is not
  included.
- **Where the reference values come from** (papers, the group's earlier models, what is reconstructed):
  [BENCHMARK_DATA.md](phofo_sim/benchmarks/BENCHMARK_DATA.md).
- **Earlier wording.** This file was condensed on 14 November 2026 and regrouped on 23 November 2026 (no number
  changed). On 15 December 2026 the heat part was split into three (Heat, Nanoparticles heated by light,
  Photothermal forces and thermo-optics) and condensed, and superseded runs elsewhere dropped, keeping what they
  decided or showed. On 22 December 2026 it was split by topic (no text changed) and the code reviews condensed.

<!-- contents: start -->
## Contents

- [Exact answers](validation/record/exact-answers.md)
  - [Mie sphere](validation/record/exact-answers.md#mie-sphere)
    - [Mie sphere Q: what sets its error](validation/record/exact-answers.md#mie-sphere-q-what-sets-its-error)
    - [Mie sphere: the multiplet, the PML and the octant](validation/record/exact-answers.md#mie-sphere-the-multiplet-the-pml-and-the-octant)
  - [Elastic box](validation/record/exact-answers.md#elastic-box)
  - [Analytic Bloch bands](validation/record/exact-answers.md#analytic-bloch-bands)
  - [Oblique mirror planes and other lattices](validation/record/exact-answers.md#oblique-mirror-planes-and-other-lattices)
  - [g0 against exact answers: Mie sphere under a dilation](validation/record/exact-answers.md#g0-against-exact-answers-mie-sphere-under-a-dilation)
  - [Complex coupling: the shape derivative of the complex eigenvalue](validation/record/exact-answers.md#complex-coupling-the-shape-derivative-of-the-complex-eigenvalue)
  - [Complex coupling: exact answers on spheres](validation/record/exact-answers.md#complex-coupling-exact-answers-on-spheres)
  - [Coupling with a dispersive metal](validation/record/exact-answers.md#coupling-with-a-dispersive-metal)
  - [Modes and spectra with ε(ω)](validation/record/exact-answers.md#modes-and-spectra-with-εω)
  - [Complex coupling: what g_κ needs](validation/record/exact-answers.md#complex-coupling-what-g_κ-needs)
  - [Complex mode volume and the shift of a small particle](validation/record/exact-answers.md#complex-mode-volume-and-the-shift-of-a-small-particle)
  - [Prestressed mechanics against exact answers](validation/record/exact-answers.md#prestressed-mechanics-against-exact-answers)
  - [Thin films against exact answers](validation/record/exact-answers.md#thin-films-against-exact-answers)
  - [Driven responses: a dipole in free space, and the Mie sphere decomposed](validation/record/exact-answers.md#driven-responses-a-dipole-in-free-space-and-the-mie-sphere-decomposed)
  - [Ports: a straight waveguide, and the Chan 2012 cavity's transmission](validation/record/exact-answers.md#ports-a-straight-waveguide-and-the-chan-2012-cavitys-transmission)
  - [Piezoelectric plate and cell](validation/record/exact-answers.md#piezoelectric-plate-and-cell)
  - [Piezoelectric bulk waves](validation/record/exact-answers.md#piezoelectric-bulk-waves)
  - [Piezoelectric surface waves](validation/record/exact-answers.md#piezoelectric-surface-waves)
  - [Piezoelectric plates: Lamb and SH waves](validation/record/exact-answers.md#piezoelectric-plates-lamb-and-sh-waves)
  - [Piezoelectric statics: a strip, a bimorph and a shear-actuated beam](validation/record/exact-answers.md#piezoelectric-statics-a-strip-a-bimorph-and-a-shear-actuated-beam)
  - [Piezoelectric resonator: the PZT-4 cube](validation/record/exact-answers.md#piezoelectric-resonator-the-pzt-4-cube)
  - [Piezoelectric resonators: PZT-5H disks against d/t](validation/record/exact-answers.md#piezoelectric-resonators-pzt-5h-disks-against-dt)
- [Code against code](validation/record/code-against-code.md)
  - [Ren2020 migration test](validation/record/code-against-code.md#ren2020-migration-test)
  - [`geom.slab` against the nanobeam builders](validation/record/code-against-code.md#geomslab-against-the-nanobeam-builders)
  - [`slab.from_gds` against the fab JSON](validation/record/code-against-code.md#slabfrom_gds-against-the-fab-json)
  - [The device builders: one-sided cavities, sloped walls, chains and layered cells](validation/record/code-against-code.md#the-device-builders-one-sided-cavities-sloped-walls-chains-and-layered-cells)
  - [Plane waves on periodic cells: gratings and metasurfaces](validation/record/code-against-code.md#plane-waves-on-periodic-cells-gratings-and-metasurfaces)
- [Nanobeams and disks](validation/record/nanobeams-and-disks.md)
  - [Chan 2012 cavity](validation/record/nanobeams-and-disks.md#chan-2012-cavity)
    - [Chan 2012 cavity: mesh convergence](validation/record/nanobeams-and-disks.md#chan-2012-cavity-mesh-convergence)
    - [Chan 2012 cavity: modes and g0](validation/record/nanobeams-and-disks.md#chan-2012-cavity-modes-and-g0)
    - [Chan 2012 cavity: why MB and PE add](validation/record/nanobeams-and-disks.md#chan-2012-cavity-why-mb-and-pe-add)
  - [Chan 2012 mirror cell: band gaps](validation/record/nanobeams-and-disks.md#chan-2012-mirror-cell-band-gaps)
  - [Pennec 2011 corrugated cell: band gaps](validation/record/nanobeams-and-disks.md#pennec-2011-corrugated-cell-band-gaps)
  - [Balram 2014 GaAs disk](validation/record/nanobeams-and-disks.md#balram-2014-gaas-disk)
  - [Leijssen 2017 sliced nanobeam](validation/record/nanobeams-and-disks.md#leijssen-2017-sliced-nanobeam)
  - [La Gala 2022 sliced nanobeams on notches](validation/record/nanobeams-and-disks.md#la-gala-2022-sliced-nanobeams-on-notches)
  - [Primo 2020 split beam](validation/record/nanobeams-and-disks.md#primo-2020-split-beam)
  - [Primo 2020 ring beside an absorber](validation/record/nanobeams-and-disks.md#primo-2020-ring-beside-an-absorber)
- [Snowflake C-hole cavities and cells](validation/record/snowflake-c-hole-cavities-and-cells.md)
  - [The cavities on the new default mesh](validation/record/snowflake-c-hole-cavities-and-cells.md#the-cavities-on-the-new-default-mesh)
  - [Chen 2026 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-cavity)
    - [Chen 2026 on the default mesh](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-on-the-default-mesh)
    - [Which inputs move Chen 2026 towards the paper](validation/record/snowflake-c-hole-cavities-and-cells.md#which-inputs-move-chen-2026-towards-the-paper)
    - [Where the Chen 2026 cavity needs its fine fillets](validation/record/snowflake-c-hole-cavities-and-cells.md#where-the-chen-2026-cavity-needs-its-fine-fillets)
    - [The Chen 2026 cavity's mesh convergence](validation/record/snowflake-c-hole-cavities-and-cells.md#the-chen-2026-cavitys-mesh-convergence)
    - [Chen 2026 and Kersul 2023 cavities against the group's earlier models](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-and-kersul-2023-cavities-against-the-groups-earlier-models)
  - [Kersul 2023 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#kersul-2023-cavity)
    - [Kersul 2023 on the default mesh](validation/record/snowflake-c-hole-cavities-and-cells.md#kersul-2023-on-the-default-mesh)
  - [Ren 2020 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#ren-2020-cavity)
    - [Ren 2020 on the default mesh](validation/record/snowflake-c-hole-cavities-and-cells.md#ren-2020-on-the-default-mesh)
    - [What could close the Ren 2020 g0 gap](validation/record/snowflake-c-hole-cavities-and-cells.md#what-could-close-the-ren-2020-g0-gap)
  - [C-hole mirror cells: optical bands](validation/record/snowflake-c-hole-cavities-and-cells.md#c-hole-mirror-cells-optical-bands)
    - [Chen 2026 mirror cell with 8 rows](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-mirror-cell-with-8-rows)
    - [C-hole mirror cells: optical bands at X](validation/record/snowflake-c-hole-cavities-and-cells.md#c-hole-mirror-cells-optical-bands-at-x)
  - [C-hole line cells: mechanical bands](validation/record/snowflake-c-hole-cavities-and-cells.md#c-hole-line-cells-mechanical-bands)
  - [Safavi-Naeini 2014 crystal](validation/record/snowflake-c-hole-cavities-and-cells.md#safavi-naeini-2014-crystal)
    - [Safavi-Naeini 2014 crystal at full level](validation/record/snowflake-c-hole-cavities-and-cells.md#safavi-naeini-2014-crystal-at-full-level)
    - [The snowflake cell](validation/record/snowflake-c-hole-cavities-and-cells.md#the-snowflake-cell)
- [Zippers](validation/record/zippers.md)
  - [Chan 2009 zipper](validation/record/zippers.md#chan-2009-zipper)
    - [Chan 2009 zipper: the MHz modes under 1 GPa](validation/record/zippers.md#chan-2009-zipper-the-mhz-modes-under-1-gpa)
    - [Chan 2009 zipper: the cross-section and the labels](validation/record/zippers.md#chan-2009-zipper-the-cross-section-and-the-labels)
    - [Chan 2009 zipper: g_OM](validation/record/zippers.md#chan-2009-zipper-g_om)
  - [Eichenfield 2009 zipper](validation/record/zippers.md#eichenfield-2009-zipper)
  - [g0's mass with a solid in the optical PML](validation/record/zippers.md#g0s-mass-with-a-solid-in-the-optical-pml)
  - [Zipper of two Chan 2012 beams](validation/record/zippers.md#zipper-of-two-chan-2012-beams)
- [Stressed strings and films](validation/record/stressed-strings-and-films.md)
  - [Unterreithmeier 2010 strings](validation/record/stressed-strings-and-films.md#unterreithmeier-2010-strings)
  - [Reinhardt 2016 trampoline](validation/record/stressed-strings-and-films.md#reinhardt-2016-trampoline)
  - [Shin 2022 spiderweb](validation/record/stressed-strings-and-films.md#shin-2022-spiderweb)
  - [Bereyhi 2022 tree](validation/record/stressed-strings-and-films.md#bereyhi-2022-tree)
  - [Stressed films: Mindlin plates and a nonlinear release](validation/record/stressed-strings-and-films.md#stressed-films-mindlin-plates-and-a-nonlinear-release)
  - [Iwase 2012 beams past buckling](validation/record/stressed-strings-and-films.md#iwase-2012-beams-past-buckling)
  - [Solving on the released shape](validation/record/stressed-strings-and-films.md#solving-on-the-released-shape)
  - [Cooldown stress: aluminium and oxide on silicon](validation/record/stressed-strings-and-films.md#cooldown-stress-aluminium-and-oxide-on-silicon)
- [Heat](validation/record/heat.md)
  - [Hui 2026 cantilevers and microbridges](validation/record/heat.md#hui-2026-cantilevers-and-microbridges)
  - [Heat against exact answers](validation/record/heat.md#heat-against-exact-answers)
  - [Heat in time against exact answers](validation/record/heat.md#heat-in-time-against-exact-answers)
  - [Heat across interfaces](validation/record/heat.md#heat-across-interfaces)
- [Nanoparticles heated by light](validation/record/nanoparticles-heated-by-light.md)
  - [A particle in a plane wave](validation/record/nanoparticles-heated-by-light.md#a-particle-in-a-plane-wave)
  - [A gold sphere on a substrate under CW light](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-on-a-substrate-under-cw-light)
  - [A gold sphere in water: the chain](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-in-water-the-chain)
  - [A silicon sphere on glass: on and off resonance](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-glass-on-and-off-resonance)
  - [A silicon sphere on a membrane: the contact](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-a-membrane-the-contact)
  - [Gold disks on sapphire: cooling through G](validation/record/nanoparticles-heated-by-light.md#gold-disks-on-sapphire-cooling-through-g)
  - [A gold disk on a silica membrane under a pulse train](validation/record/nanoparticles-heated-by-light.md#a-gold-disk-on-a-silica-membrane-under-a-pulse-train)
  - [A gold disk on 15 and 50 nm silicon nitride](validation/record/nanoparticles-heated-by-light.md#a-gold-disk-on-15-and-50-nm-silicon-nitride)
  - [A gold rod on quartz in air](validation/record/nanoparticles-heated-by-light.md#a-gold-rod-on-quartz-in-air)
  - [A silicon nanoblock cooling on quartz](validation/record/nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz)
- [Photothermal forces and thermo-optics](validation/record/photothermal-forces-and-thermo-optics.md)
  - [The photothermal force and its backaction against exact answers](validation/record/photothermal-forces-and-thermo-optics.md#the-photothermal-force-and-its-backaction-against-exact-answers)
  - [Jansen 2026 zipper](validation/record/photothermal-forces-and-thermo-optics.md#jansen-2026-zipper)
  - [Primo 2021 disk](validation/record/photothermal-forces-and-thermo-optics.md#primo-2021-disk)
  - [Ortiz 2024 crystal](validation/record/photothermal-forces-and-thermo-optics.md#ortiz-2024-crystal)
  - [Burek 2016 diamond crystal](validation/record/photothermal-forces-and-thermo-optics.md#burek-2016-diamond-crystal)
  - [Hauer 2019 claw](validation/record/photothermal-forces-and-thermo-optics.md#hauer-2019-claw)
  - [Eichenfield 2009 zipper: heat](validation/record/photothermal-forces-and-thermo-optics.md#eichenfield-2009-zipper-heat)
  - [Carmon 2004: bistability and the thermal triangle](validation/record/photothermal-forces-and-thermo-optics.md#carmon-2004-bistability-and-the-thermal-triangle)
  - [Schneider 2019 beam](validation/record/photothermal-forces-and-thermo-optics.md#schneider-2019-beam)
  - [Silicon conductivity of films and wires](validation/record/photothermal-forces-and-thermo-optics.md#silicon-conductivity-of-films-and-wires)
- [Piezoelectric devices](validation/record/piezoelectric-devices.md)
  - [Arrangoiz-Arriola 2018: the mirror cell and the defect cavity](validation/record/piezoelectric-devices.md#arrangoiz-arriola-2018-the-mirror-cell-and-the-defect-cavity)
  - [Stockill 2022: GaP on a MoRe resonator](validation/record/piezoelectric-devices.md#stockill-2022-gap-on-a-more-resonator)
  - [Weaver 2024: the LiNbO3 block on MoRe](validation/record/piezoelectric-devices.md#weaver-2024-the-linbo3-block-on-more)
  - [Bochmann 2013: AlN beam with a sandwich electrode](validation/record/piezoelectric-devices.md#bochmann-2013-aln-beam-with-a-sandwich-electrode)
  - [Chiappina 2023: LiNbO3 on silicon, a piezo box](validation/record/piezoelectric-devices.md#chiappina-2023-linbo3-on-silicon-a-piezo-box)
  - [Mirhosseini 2020: the silicon OMC of an AlN-on-SOI transducer](validation/record/piezoelectric-devices.md#mirhosseini-2020-the-silicon-omc-of-an-aln-on-soi-transducer)
  - [Jiang 2019 and 2020: LiNbO3 nanobeams, and Dahmani 2020's IDT](validation/record/piezoelectric-devices.md#jiang-2019-and-2020-linbo3-nanobeams-and-dahmani-2020s-idt)
  - [Shao 2019: Δn of a LiNbO3 acousto-optic modulator](validation/record/piezoelectric-devices.md#shao-2019-δn-of-a-linbo3-acousto-optic-modulator)
  - [Sarabalis 2020: k² of an IDT on LiNbO3 on sapphire against the angle](validation/record/piezoelectric-devices.md#sarabalis-2020-k²-of-an-idt-on-linbo3-on-sapphire-against-the-angle)
  - [Han 2016 and Chu 2017: bulk acoustic resonators](validation/record/piezoelectric-devices.md#han-2016-and-chu-2017-bulk-acoustic-resonators)
  - [What the device benchmarks found in phofo_sim](validation/record/piezoelectric-devices.md#what-the-device-benchmarks-found-in-phofo_sim)
- [Meshing and PML](validation/record/meshing-and-pml.md)
  - [Mesh targets](validation/record/meshing-and-pml.md#mesh-targets)
    - [The mesh targets, calibrated](validation/record/meshing-and-pml.md#the-mesh-targets-calibrated)
    - [Mesh targets: a size factor for features](validation/record/meshing-and-pml.md#mesh-targets-a-size-factor-for-features)
    - [Mesh targets: first measurements](validation/record/meshing-and-pml.md#mesh-targets-first-measurements)
  - [Thin-feature detection](validation/record/meshing-and-pml.md#thin-feature-detection)
    - [Thin-feature detection on rounded snowflakes](validation/record/meshing-and-pml.md#thin-feature-detection-on-rounded-snowflakes)
    - [Meshes that repeat, and thin-feature detection](validation/record/meshing-and-pml.md#meshes-that-repeat-and-thin-feature-detection)
  - [Swept PML layers around a cylinder](validation/record/meshing-and-pml.md#swept-pml-layers-around-a-cylinder)
  - [The mechanical PML of omc_ngs](validation/record/meshing-and-pml.md#the-mechanical-pml-of-omc_ngs)
  - [Thin films as prisms (model.Film)](validation/record/meshing-and-pml.md#thin-films-as-prisms-modelfilm)
- [Solvers, forms and code review](validation/record/solvers-forms-and-code-review.md)
  - [Apple Accelerate as the direct solver](validation/record/solvers-forms-and-code-review.md#apple-accelerate-as-the-direct-solver)
  - [cuDSS as the direct solver](validation/record/solvers-forms-and-code-review.md#cudss-as-the-direct-solver)
  - [PARDISO](validation/record/solvers-forms-and-code-review.md#pardiso)
    - [PARDISO through NGSolve](validation/record/solvers-forms-and-code-review.md#pardiso-through-ngsolve)
    - [PARDISO scaling and matching on `mtype 6`](validation/record/solvers-forms-and-code-review.md#pardiso-scaling-and-matching-on-mtype-6)
    - [Bloch forms and PARDISO pivoting](validation/record/solvers-forms-and-code-review.md#bloch-forms-and-pardiso-pivoting)
  - [Faster paths of 7 December 2026](validation/record/solvers-forms-and-code-review.md#faster-paths-of-7-december-2026)
  - [NGSolve's TaskManager with 2 threads on Windows](validation/record/solvers-forms-and-code-review.md#ngsolves-taskmanager-with-2-threads-on-windows)
  - [Quadrature of the mechanical eigenproblem](validation/record/solvers-forms-and-code-review.md#quadrature-of-the-mechanical-eigenproblem)
  - [Symmetry of the forms](validation/record/solvers-forms-and-code-review.md#symmetry-of-the-forms)
  - [Code reviews](validation/record/solvers-forms-and-code-review.md#code-reviews)
    - [Review of the code for readability](validation/record/solvers-forms-and-code-review.md#review-of-the-code-for-readability)
    - [Review of the code: solver setting, detection, folded elements, tests](validation/record/solvers-forms-and-code-review.md#review-of-the-code-solver-setting-detection-folded-elements-tests)
    - [Review of the heat-in-time and nanoparticle code](validation/record/solvers-forms-and-code-review.md#review-of-the-heat-in-time-and-nanoparticle-code)
    - [Review of the code merged from 15 to 18 December](validation/record/solvers-forms-and-code-review.md#review-of-the-code-merged-from-15-to-18-december)
    - [Review of the package code merged on 21 December](validation/record/solvers-forms-and-code-review.md#review-of-the-package-code-merged-on-21-december)
    - [Solver warnings that were rounding](validation/record/solvers-forms-and-code-review.md#solver-warnings-that-were-rounding)
  - [Checks before merging, 26 November 2026](validation/record/solvers-forms-and-code-review.md#checks-before-merging-26-november-2026)
- [Inverse design](validation/record/inverse-design.md)
  - [The pixel model and its gradients](validation/record/inverse-design.md#the-pixel-model-and-its-gradients)
  - [The optimizers](validation/record/inverse-design.md#the-optimizers)
  - [The gap rule on a connected centre line](validation/record/inverse-design.md#the-gap-rule-on-a-connected-centre-line)
  - [Necks into narrow pockets](validation/record/inverse-design.md#necks-into-narrow-pockets)
  - [The outline of a pixel design](validation/record/inverse-design.md#the-outline-of-a-pixel-design)
<!-- contents: end -->

## Summary

**Status.** *pass*: within the tolerance, or within what the reference can tell; *explained*: outside it, with the
most likely cause given; *open*: outside it, the cause not found; *not reproduced*: the reference's numbers do not
follow from what it states. **mesh**: the preset (`mesh.preset`), or the element size where the run sets its own (—:
set in the test); **order**: the element order.

A row marked "cross-check" compares with the group's own earlier model of the same device. There, *pass* means that the
two codes agree, not that the paper's result is reproduced.

| what | against | status | agreement | mesh | order | section |
| --- | --- | --- | --- | --- | --- | --- |
| **Exact answers** | | | | | | |
| Elastic box, 12 modes | exact | pass | 1.6e-5 (full: 1.1e-7) | smoke | 4 | [Elastic box](validation/record/exact-answers.md#elastic-box) |
| Bloch bands, waveguide and channel cells | exact | pass | 2e-3, 1e-3 | — | 3 | [Analytic Bloch bands](validation/record/exact-answers.md#analytic-bloch-bands) |
| Oblique mirror planes, hexagonal lattice | aligned planes; exact | pass | 3e-15; 4e-6 at M and K | — | 3, 4 | [Oblique mirror planes](validation/record/exact-answers.md#oblique-mirror-planes-and-other-lattices) |
| Mie sphere, TE₅ | exact | pass | f 5.5e-4, Q −0.8% (full: 7e-5, −0.04%) | smoke | 3 | [Mie sphere](validation/record/exact-answers.md#mie-sphere) |
| g0 terms, sphere under a dilation | exact | pass | MB and PE within 8.4e-4 (full: 4.5e-4) | smoke | 3 | [g0 under a dilation](validation/record/exact-answers.md#g0-against-exact-answers-mie-sphere-under-a-dilation) |
| Complex g0: the MB volume form as dω̃/dx | finite difference of the complex eigenvalue | pass | Re 3e-8, Im 1.6e-6 of Im (Q 3 to 31) | smoke | 2 | [Complex coupling: shape derivative](validation/record/exact-answers.md#complex-coupling-the-shape-derivative-of-the-complex-eigenvalue) |
| Complex g0: what g_κ needs (PML, mesh) | exact (Mie dilation) | pass | the PML's reflection R moves dκ/κ by 40 to 130 R (Q by 3 to 12 R): A = 2 k₀ Im(α) d ≥ 12, by thickness, with k₀ Im(α) h ≤ 1.5 in the PML; at Q ≥ 10⁴ the mesh outside, and order 4 for the surface form | smoke | 3 | [Complex coupling: what g_κ needs](validation/record/exact-answers.md#complex-coupling-what-g_κ-needs) |
| Complex g0: sphere dilated, coated sphere with one face moving | exact (Mie, layered Mie) | pass | full: Re dω̃/ω̃ 5e-4; dκ/κ: MB 2.4e-3 (coated), 5.9e-2 (dilation, the PML's reflection), PE 8.3e-3; Q 47 to 5100 | smoke, full | 3 | [Complex coupling: spheres](validation/record/exact-answers.md#complex-coupling-exact-answers-on-spheres) |
| g0 with a dispersive metal: the plasmon of a sphere under a dilation | exact (Mie, ε following ω) | pass | volume 2e-3 (order 4: 2e-4), surface 5e-2 (finer: 6e-4), PE 2e-4 | — | 3 | [Dispersive metal](validation/record/exact-answers.md#coupling-with-a-dispersive-metal) |
| Modes and spectra with ε(ω): the plasmon of a Drude and a gold sphere, gold in water from 450 to 700 nm | exact (Mie, ε following ω) | pass | complex f 6e-5 (order 4: 2e-5), gold 3e-6; Q_abs and Q_ext within 8.1e-5 | smoke | 3 | [ε(ω)](validation/record/exact-answers.md#modes-and-spectra-with-εω) |
| A plasmon in the gap between silver and gold (Drude-Lorentz): mode, mode volume, where its light goes | Lalanne 2019 (five codes); the loss rates add up to κ, exact | pass; Im Ṽ 3.7% low | λ̃ 4.2e-4 (Im 3.4e-3), Re Ṽ 1.4e-3, sum of the rates 2.4e-5 | smoke, full | 3 | [ε(ω)](validation/record/exact-answers.md#modes-and-spectra-with-εω) |
| Plasmons with ε(ω): a crystal, a gold rod (mode, mode volume, a dipole's spectrum), a flat face | Lalanne 2019 (seven codes); Sauvan 2013; exact | pass; the rod's 2.4 nm unexplained | crystal 7.7e-6 (Im 4.8e-4); rod 0.26%, Re Ṽ 7% (one digit printed), spectrum within 4.5%; face 1.7e-7 | smoke, full | 3 | [ε(ω)](validation/record/exact-answers.md#modes-and-spectra-with-εω) |
| Complex mode volume Ṽ: Mie TE₃, TE₅ on the axis | exact (Mie field, norm from dk/dε) | pass | 1/Ṽ within 3.8e-3, phase 1.1e-3 rad, in the sphere and in the air (Im/Re up to 0.53); the norm 1.9e-4 (TE₃: the PML, 6e-7 at A = 13) | smoke, full | 3 | [Complex mode volume](validation/record/exact-answers.md#complex-mode-volume-and-the-shift-of-a-small-particle) |
| A small bead's shift (eq 4 of [Wu 2021](https://doi.org/10.1021/acsphotonics.1c00336)) | full solves, same mesh | pass | Δω/ω within 2.6%, Δκ/κ within 2.3%, Q down beside the sphere and up inside it; the rest is the bead's size, as a² | smoke, full | 3 | [Complex mode volume](validation/record/exact-answers.md#complex-mode-volume-and-the-shift-of-a-small-particle) |
| Released SiN string: stress, modes, dilution | beam under tension | pass | σ_xx +0.15% (the clamps); f within 0.2%, D_Q within 0.4% | 0.1 µm | 2 | [Prestressed mechanics](validation/record/exact-answers.md#prestressed-mechanics-against-exact-answers) |
| Released periodic strip: stress, flexural band | exact; beam under tension | pass | σ_xx 3e-8; f 2e-5 at kh = 0.05 | — | 2 | [Prestressed mechanics](validation/record/exact-answers.md#prestressed-mechanics-against-exact-answers) |
| Cantilevers: no stress left; curl under a stress gradient | exact | pass | f 5e-6; deflection +0.3% | — | 3 | [Prestressed mechanics](validation/record/exact-answers.md#prestressed-mechanics-against-exact-answers) |
| Thin-film model: ribbon, circular plate, square membrane | exact | pass | ribbon f +0.1%, D_Q −0.2%; plate 1e-4; membrane f +0.02%, D_Q −0.7% | — | 3 | [Thin films](validation/record/exact-answers.md#thin-films-against-exact-answers) |
| Driven: dipole power; Mie TE₅ by AAA | exact; eigensolve | pass | power 1.6e-4; poles 9e-11 from the eigenvalues (full: 2.0e-4, 3.5e-9) | smoke, full | 3 | [Driven responses](validation/record/exact-answers.md#driven-responses-a-dipole-in-free-space-and-the-mie-sphere-decomposed) |
| Ports: straight waveguide; [Chan 2012](https://doi.org/10.1063/1.4747726) cavity's transmission | exact; eigensolve, coupled-mode theory | pass | \|T − 1\| 3e-4 (full: 1.4e-6); pole = eigenmode to 2e-10, peak 7e-4 from CMT; ports with a window: \|T − 1\| 2e-4, 2e-11 in the guide beside; port modes of a 2D solve: 4e-4 | smoke, full (windows, 2D: smoke) | 2 | [Ports](validation/record/exact-answers.md#ports-a-straight-waveguide-and-the-chan-2012-cavitys-transmission) |
| Piezoelectric plate and cell: first-order shift, coupled f_p and f_s, C0, C_m, admittance (one- and two-port), lumped circuit, g_EO, a stiffened Bloch band | exact (IEEE Std 176) | pass | 3e-7; Y 5e-7 | 0.1 µm | 3 | [Piezoelectric plate and cell](validation/record/exact-answers.md#piezoelectric-plate-and-cell) |
| Piezoelectric bulk waves: LiNbO3 along z, y, x; GaAs [111]; AlN off axis | stiffened Christoffel equation | pass | 1.3e-7 | λ/10 | 3 | [Piezoelectric bulk waves](validation/record/exact-answers.md#piezoelectric-bulk-waves) |
| Piezoelectric surface waves: GaAs (001)[110] and its null along [100], LiNbO3 YZ and 128° Y-X, ST-X quartz, free and metallized | half-space (partial waves); [Aref 2016](https://arxiv.org/abs/1506.01631), [Royer 2022](https://doi.org/10.1002/9781119902942) Table 3.1 | pass | v 3.6e-5, K² 1.5e-3 (full: 6.4e-6, 4.6e-4); published v 7e-4, K² 0.9% | λ/12 | 3 | [Piezoelectric surface waves](validation/record/exact-answers.md#piezoelectric-surface-waves) |
| Piezoelectric plates: the lowest Lamb and SH waves of GaAs and X-cut LiNbO3 at kh = 1.5, free and metallized | exact plate (partial waves); [Ostrovskii 2007](https://arxiv.org/abs/0712.1566), [Joshi & Jin 1991](https://doi.org/10.1063/1.349133), [Kuznetsova 2001](https://doi.org/10.1109/58.896145) | pass | v 4.5e-7 (full 1.6e-9), K² 1.6e-6; published 6e-4, 5e-6, 5e-4 | λ/12 | 3 | [Piezoelectric plates](validation/record/exact-answers.md#piezoelectric-plates-lamb-and-sh-waves) |
| Piezoelectric statics: PZT-4 strip in pure bending, PVDF bimorph, shear-actuated sandwich beam | exact (Parton, Ansys VM231); beam theory, MathWorks; paper's simulation ([Mahmud 2021](https://arxiv.org/abs/2110.11834)) | pass | strip 3e-14; bimorph 1e-3 / 4e-3; shear beam 3.4% (constants) | 4 mm | 2–3 | [Piezoelectric statics](validation/record/exact-answers.md#piezoelectric-statics-a-strip-a-bimorph-and-a-shear-actuated-beam) |
| PZT-4 cube, shorted and open | Abaqus Benchmarks 1.8.1; measured, [Boucher 1981](https://doi.org/10.1109/T-SU.1981.31270) | pass | Abaqus 0.4%; measured 2.2% | 2.5 mm | 3 | [PZT-4 cube](validation/record/exact-answers.md#piezoelectric-resonator-the-pzt-4-cube) |
| PZT-5H disks, d/t 0.2 to 5, series resonances | [Kunkel 1990](https://doi.org/10.1109/58.56492) (axisymmetric FE, read off Fig. 2) | pass | mode 1 1.1%, mode 2 3.3% | t/4 | 3 | [PZT-5H disks](validation/record/exact-answers.md#piezoelectric-resonators-pzt-5h-disks-against-dt) |
| Plane wave on a periodic cell: a uniform film as the pattern, 4 incidences (s, p, circular; from above and below) | exact (transfer matrix) | pass | R within 6.6e-4, R + T within 1.1e-3 (smoke, order 3: 2.7e-3, 1.3e-3; order 2: 1.8e-2, 3.9e-2) | fine | 3 | [Periodic cells](validation/record/code-against-code.md#plane-waves-on-periodic-cells-gratings-and-metasurfaces) |
| **Code against code** | | | | | | |
| Ren2020 test cavity, same mesh | omc_ngs | pass | f 1e-14, g0 3e-10 | omc_ngs's | 2 | [Ren2020 migration test](validation/record/code-against-code.md#ren2020-migration-test) |
| `slab.planar` | the nanobeam builders | pass | modes 1e-4 | smoke | 2 | [geom.slab](validation/record/code-against-code.md#geomslab-against-the-nanobeam-builders) |
| `slab.from_gds` | the fab JSON | pass | a round trip of YF4 through GDS: holes to 0.05 nm, 14 modes within 9e-5 | smoke | 2 | [slab.from_gds](validation/record/code-against-code.md#slabfrom_gds-against-the-fab-json) |
| Metallic lamellar grating, TE and TM ([Li & Haggans 1993](https://doi.org/10.1364/JOSAA.10.001184), [Granet 1999](https://doi.org/10.1364/JOSAA.16.002510)) | modal method; RCWA here | pass | R₀, R₋₁ within 6e-6 in TE and TM (smoke: 4e-4); Granet's TE labels swapped | fine | 3 | [Periodic cells](validation/record/code-against-code.md#plane-waves-on-periodic-cells-gratings-and-metasurfaces) |
| Crossed checkerboard grating ([Li 1997](https://doi.org/10.1364/JOSAA.14.002758)), 9 transmitted orders | FMM | pass | 8 orders within 0.022 points; T₀₀ +0.085, as Demésy's FEM (+0.091): Li's truncation; R + T − 1 = 4.5e-5 | fine | 3 | [Periodic cells](validation/record/code-against-code.md#plane-waves-on-periodic-cells-gratings-and-metasurfaces) |
| **Nanobeams and disks** | | | | | | |
| [Chan 2012](https://doi.org/10.1063/1.4747726) mirror cell, both gaps | paper; group's earlier model (cross-check) | pass | within 0.6%; mechanical gap 0.1% | smoke to fine | 2, 3 | [Chan 2012 mirror cell](validation/record/nanobeams-and-disks.md#chan-2012-mirror-cell-band-gaps) |
| [Pennec 2011](https://doi.org/10.1063/1.3675799) corrugated cell, both gaps | papers (text) | pass | full phononic gap −0.8%, −1.1% ([Oudich 2014](https://doi.org/10.1103/PhysRevB.89.245122)); oe gap's lower edge −2.0% | smoke, fine | 2 | [Pennec 2011 corrugated cell](validation/record/nanobeams-and-disks.md#pennec-2011-corrugated-cell-band-gaps) |
| [Pennec 2011](https://doi.org/10.1063/1.3675799) corrugated cell, oe gap's upper edge | paper (text) | explained | a flat stub band at 0.288 a/λ inside the gap; [Mercadé 2020](https://doi.org/10.1515/nanoph-2020-0148)'s bands show it too | smoke, fine | 2 | [Pennec 2011 corrugated cell](validation/record/nanobeams-and-disks.md#pennec-2011-corrugated-cell-band-gaps) |
| [Chan 2012](https://doi.org/10.1063/1.4747726) cavity | group's earlier model (cross-check) | pass | f_o +0.05%, f_m +0.2%, m_eff 0.0%, g0 +0.5% | medium | 2 | [Chan 2012 cavity](validation/record/nanobeams-and-disks.md#chan-2012-cavity) |
| [Balram 2014](https://doi.org/10.1364/OPTICA.1.000414) GaAs disk | paper (figure) | pass | g_MB 1.5%, g_PE 1.2%, g0 1.1% | smoke, medium | 2 | [Balram 2014 GaAs disk](validation/record/nanobeams-and-disks.md#balram-2014-gaas-disk) |
| [Chan 2012](https://doi.org/10.1063/1.4747726) cavity | paper | explained | f_o −0.2%, f_m +0.9%; g0 1038 for 860 kHz: MB and PE add here and partly cancel in the paper, most likely its sign of MB ([Chan's thesis](https://doi.org/10.7907/zrfk-2w24) has them opposite in all three of its designs) | medium | 2 | [Chan 2012 cavity](validation/record/nanobeams-and-disks.md#chan-2012-cavity) |
| [Leijssen 2017](https://doi.org/10.1038/ncomms16024) sliced nanobeam on its pads | paper (simulated; f_o measured); group's earlier model (cross-check) | pass | f_o −1.0%, m_eff +0.4%, dω/dx −0.4%; earlier model: f_o +0.02%, f_m −0.3% | smoke, medium | 2 | [Leijssen 2017](validation/record/nanobeams-and-disks.md#leijssen-2017-sliced-nanobeam) |
| [Leijssen 2017](https://doi.org/10.1038/ncomms16024), x_zpf and g0 | paper (simulated) | explained | x_zpf −10%, g0 −12%: the paper's x_zpf needs about 3.0 MHz, ours is at 3.72 | smoke, medium | 2 | [Leijssen 2017](validation/record/nanobeams-and-disks.md#leijssen-2017-sliced-nanobeam) |
| [Leijssen 2017](https://doi.org/10.1038/ncomms16024), the measured modes | measured | explained | released from its oxide pillars with [100] along the beam, as the group's devices are, +0.4%; isotropic +13%, [110] +11%; under 1 MPa left in the beam (−1%) | smoke | 2 | [Leijssen 2017](validation/record/nanobeams-and-disks.md#leijssen-2017-sliced-nanobeam) |
| [La Gala 2022](https://doi.org/10.1088/1361-6463/ac569d) sliced nanobeams on notches | measured | open | cubic Si, [100] along the beam (the group's orientation), at full: unstressed 2.5× low at 10 µm (the paper's Fig. 5); released from the buried oxide (−450 MPa, 4 µm undercut) a/b against Fig. 5(c)'s three-device average within 1.0% at 0, 1, 3 µm, +17.6% at 10 µm (+15.0% with the SEM's 0.24 µm notch), whose common mode no stress or geometry from the files fits (a device effect; compared only as a note) | smoke, medium | 2 | [La Gala 2022](validation/record/nanobeams-and-disks.md#la-gala-2022-sliced-nanobeams-on-notches) |
| [Primo 2020](https://doi.org/10.1103/PhysRevLett.125.233601) ring beside an absorber, complex g0 | paper's simulation (moving mesh) | pass | g_ω: MB 0.11%, PE 0.008%; g_κ within 0.48% (fine: 0.37%), g_κ,PE following Q (−0.24 to −0.53%; fine −0.13 to −0.44%); without the dispersion term g_κ,PE +6.6 to +8.3% | medium | 3 | [Primo 2020 ring](validation/record/nanobeams-and-disks.md#primo-2020-ring-beside-an-absorber) |
| [Primo 2020](https://doi.org/10.1103/PhysRevLett.125.233601) split beam, complex g0 | paper's simulation (QNM); their f and κ over the offset | explained | f within 0.07%, Q 0.2 to 4.6%; G_κ +3 to +5% (their κ's slope within 0.6%); G_ω −6 to −11%: their QNM G_ω is 5 to 19% above their own f's slope, ours within its spread (integrated 0–100 nm: 162.6 GHz, theirs 178.9, their f rose 160.0) | smoke | 3 | [Primo 2020 split beam](validation/record/nanobeams-and-disks.md#primo-2020-split-beam) |
| **Snowflake C-hole cavities and cells** | | | | | | |
| [Chen 2026](https://doi.org/10.1038/s41467-025-67956-2) cavity | group's earlier model (cross-check) | pass | f_o +0.02%, f_m −4.3 MHz, g0 −0.1% | smoke, the default mesh | 2 | [Chen 2026 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-cavity) |
| [Kersul 2023](https://doi.org/10.1063/5.0135407) cavity, √Σg0² | paper; group's earlier model (cross-check) | pass | +0.7%; −0.4% | smoke, the default mesh | 2 | [Kersul 2023 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#kersul-2023-cavity) |
| [Ren 2020](https://doi.org/10.1038/s41467-020-17182-9) cavity | group's earlier model (cross-check) | pass | f_o −0.03%, f_m −1.8 MHz, g0 −0.2% | smoke, the default mesh | 2 | [Ren 2020 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#ren-2020-cavity) |
| C-hole mirror cells, mechanical gap | papers | pass | Chen −0.3%, −0.5%; Ren −0.9%, −1.3% | smoke | 2 | [C-hole line cells](validation/record/snowflake-c-hole-cavities-and-cells.md#c-hole-line-cells-mechanical-bands) |
| [Chen 2026](https://doi.org/10.1038/s41467-025-67956-2) cavity | paper | explained | −0.53%, +26 MHz, −1.2%; with a 32.5 nm C-hole fillet −0.03%, −2.8 MHz, +0.35% | smoke, the default mesh | 2 | [Chen 2026 cavity](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-cavity) |
| [Ren 2020](https://doi.org/10.1038/s41467-020-17182-9) cavity | paper | explained | g0 −23%: most likely the paper's g0 (strain without ½) | smoke, the default mesh | 2 | [What could close the Ren 2020 g0 gap](validation/record/snowflake-c-hole-cavities-and-cells.md#what-could-close-the-ren-2020-g0-gap) |
| C-hole mirror cells, optical gap | papers | explained | Chen +0.8%, +0.1% as the cavity mode's class (y PEC), lower edge the crystal's first band; Ren +1.3%, −0.9% as free in both classes; one definition for both misses by 5-11%: the papers define the gap differently | smoke | 2 | [C-hole mirror cells](validation/record/snowflake-c-hole-cavities-and-cells.md#c-hole-mirror-cells-optical-bands) |
| [Safavi-Naeini 2014](https://doi.org/10.1103/PhysRevLett.112.153603) crystal | paper | explained | optical −2.0%, −1.7%; mechanical +5.5% (fails its 4%), −0.1%: most likely the paper's r ≈ 205 nm | fine | 3 | [Safavi-Naeini 2014 crystal](validation/record/snowflake-c-hole-cavities-and-cells.md#safavi-naeini-2014-crystal) |
| **Zippers** | | | | | | |
| [Eichenfield 2009](https://doi.org/10.1038/nature08061) zipper | paper (FEM); measured | pass | h1 −3.1% at the stated 0.75 GPa; static L_OM −6.6%; λ_c +1.3%; h1d's L_OM −18% of the measured | 0.12 µm; medium | 2 | [Eichenfield 2009 zipper](validation/record/zippers.md#eichenfield-2009-zipper) |
| [Chan 2009](https://doi.org/10.1364/OE.17.003802) zipper, g_OM of h1d, h3d, h9d | paper (Table 1) | pass | +5.9%, −4.9%, −8.7%; the common modes 0 | medium | 2 | [Chan 2009 zipper: g_OM](validation/record/zippers.md#chan-2009-zipper-g_om) |
| [Chan 2009](https://doi.org/10.1364/OE.17.003802) zipper, 18 MHz modes under 1 GPa | paper's simulation | not reproduced | flexural +8 to +17%, twisting +21%, compression +40%: below what the paper's Y, ρ and l allow; rails of 75 nm fit the flexural modes to 3% but leave h9 −8%, t1 +8%, c1 +13%: no single change fits all | 0.12 µm | 2 | [Chan 2009 zipper: modes](validation/record/zippers.md#chan-2009-zipper-the-mhz-modes-under-1-gpa) |
| **Stressed strings and films** | | | | | | |
| [Unterreithmeier 2010](https://doi.org/10.1103/PhysRevLett.105.027205) strings, 23 modes | the paper's beam model | pass | f within 0.04%; D_Q within 0.5% | 0.1 µm | 2 | [Unterreithmeier 2010 strings](validation/record/stressed-strings-and-films.md#unterreithmeier-2010-strings) |
| [Bereyhi 2022](https://doi.org/10.1038/s41467-022-30586-z) tree, 9 modes | paper's simulation (table); measured; printed Q | pass | f +0.30% (one factor); peaks within 0.7%; m_eff equal for 6 of 9; Q 0.98 of the predicted | — | 3 | [Bereyhi 2022 tree](validation/record/stressed-strings-and-films.md#bereyhi-2022-tree) |
| [Reinhardt 2016](https://doi.org/10.1103/PhysRevX.6.021001) trampoline, 7 modes | paper's simulation; measured | pass | f +0.5 to +0.8%; +0.3 to +1.5%; m_eff within 5%, t2 12% | — | 3 | [Reinhardt 2016 trampoline](validation/record/stressed-strings-and-films.md#reinhardt-2016-trampoline) |
| [Shin 2022](https://doi.org/10.1002/adma.202106248) spiderweb, optimised mode | paper's simulation; measured | pass | f +0.5%, +1.5%; Q 0.98 and 0.94 of theirs, released nonlinearly (0.75 and 0.72 with the linear release); seven other modes f within 1.0%, Q within 11% | — | 3 | [Shin 2022 spiderweb](validation/record/stressed-strings-and-films.md#shin-2022-spiderweb), [nonlinear release](validation/record/stressed-strings-and-films.md#stressed-films-mindlin-plates-and-a-nonlinear-release) |
| [Iwase 2012](https://doi.org/10.1088/0960-1317/22/6/065028) beams on their oxide, past buckling | measured buckles, read off Fig. 2b | explained | by drawn length: +2 to +8% from 40 to 100 µm; +24% at 20 µm, +57% at 10 µm, ×4.4 at 4 µm (mostly the overhangs lifting); the numerics checked (mesh, Euler's post-buckling) | smoke | 2 | [Iwase 2012 beams past buckling](validation/record/stressed-strings-and-films.md#iwase-2012-beams-past-buckling) |
| [Hui 2026](https://doi.org/10.1038/s41378-026-01277-2) SOI cantilevers on their oxide | paper (FEM); measured (SI tables) | pass | the 12 lifts −1.3 to +3.6% of their FEM, nothing fitted (oxide −380 MPa, the taper measured in their SEM); −3.7 to −11.5% of the measured, as their FEM is | smoke, 3 through the layer | 2 | [Hui 2026 cantilevers and microbridges](validation/record/heat.md#hui-2026-cantilevers-and-microbridges) |
| [Hui 2026](https://doi.org/10.1038/s41378-026-01277-2) SOI microbridges on their oxide | measured (SI table); paper (FEM) | open | with the SEM's taper (6.7 µm) −29 to −46% from 50 to 180 µm, the gap growing with the length, the mesh converged (−31%, −43% at 50, 120 µm with three elements through the layer); a 3.5 µm taper puts 50, 120, 180 µm within −8 to +4%, where the cantilevers ask for 5.4 | smoke, 3 through the layer | 2 | [Hui 2026 cantilevers and microbridges](validation/record/heat.md#hui-2026-cantilevers-and-microbridges) |
| Solving on the released shape: a block shrunk 2%, alone and in air | exact (1/(1 − 0.02)); a smaller block drawn | pass | mechanical 1e-6, volume 1e-9, optical 2e-5 (1.6% on the drawn mesh); a folding shape refused | — | 2, 3 | [Solving on the released shape](validation/record/stressed-strings-and-films.md#solving-on-the-released-shape) |
| Cooldown: free block, bilayer, film stack, staged films, patterned prisms | exact; Timoshenko; tetrahedra | pass | exact to round-off; bilayer 2%; prisms against tetrahedra 1% | — | 2 | [Cooldown stress](validation/record/stressed-strings-and-films.md#cooldown-stress-aluminium-and-oxide-on-silicon) |
| [Pla 2018](https://doi.org/10.1103/PhysRevApplied.9.044014) Al wire on Si, 20 mK | paper's simulated strain, read off Fig. 10 | pass | 2% at 0.6 µm under the centre, ours 15–35% larger near the surface (scale 1.075 smoke, 1.077 full); up to 70% within 0.6 µm of the edge | smoke, full | 2, 3 | [Cooldown stress](validation/record/stressed-strings-and-films.md#cooldown-stress-aluminium-and-oxide-on-silicon) |
| [Conti 2024](https://arxiv.org/abs/2408.17382) Al contacts on SiO2/Si, 3 K | paper's simulated σ_v (Fig. 4b); measured (4a) | not reproduced | shape passes, size not reproduced: shape within 9%, 25% 1 µm from the contact; size 3.3× theirs from Al at 573 K, as if their Al carried 0.33 GPa (yield-limited, or stress-free at 249 K); from Al at 293 K within 6–13% of the measured (full: 3–12%) | smoke, full | 2 | [Cooldown stress](validation/record/stressed-strings-and-films.md#cooldown-stress-aluminium-and-oxide-on-silicon) |
| [Youssefi 2025](https://arxiv.org/abs/2501.03211) Al drums over Si trenches, 10 mK | exact; measured tension and frequency | explained | pass and explained: stress 0.6%, f 1.7% of the membrane (rim bending); measured 350 MPa, ours 427 (+22%), 2.0 MHz, ours 2.21 (+10%): film E, RT stress | full | 3 | [Cooldown stress](validation/record/stressed-strings-and-films.md#cooldown-stress-aluminium-and-oxide-on-silicon) |
| NIST Al drums on sapphire ([Teufel 2011](https://doi.org/10.1038/nature09898), [Palomaki 2013](https://doi.org/10.1038/nature11915), [Lecocq 2015](https://doi.org/10.1038/nphys3365), [Peterson 2019](https://doi.org/10.1103/PhysRevLett.123.247701)) | exact; Peterson's modes 2–5 read off Fig. 5 | pass | tension reported: stress 0.5%; Peterson's (1,1), (2,1), (0,2) over (0,1) within 0.6–2.2% (membrane: 6%); they keep 21–71% of the flat clamp's 383 MPa; stepped clamp: gap and f₀₁ of Lecocq (coverage 0.92, +245 MPa) and Teufel (0.71, −58 MPa) each fitted, not one clamp for both; converged within 0.3% and 0.9% at 0.1 µm | full | 3 | [Cooldown stress](validation/record/stressed-strings-and-films.md#cooldown-stress-aluminium-and-oxide-on-silicon) |
| **Heat** | | | | | | |
| Heated bar: static, driven, thermal modes | exact | pass | 1.1e-14; 2.1e-6; τ_n 3.7e-5 (full: 4e-14, 3e-9, 3e-7) | smoke, full | 3, 4 | [Heat](validation/record/heat.md#heat-against-exact-answers) |
| Thermal release: boxes, cooled string | exact; beam under tension | pass | u 1e-9; σ_xx +0.3% (the clamps); f 1e-3 | — | 2 | [Heat](validation/record/heat.md#heat-against-exact-answers) |
| Light as heat; thermo-optic shift; k(T) | exact | pass | 2e-4; 1e-9; Kirchhoff 1e-5 | — | 2 | [Heat](validation/record/heat.md#heat-against-exact-answers) |
| In time: bar, half-space, spot, stepped | exact; quadrature | pass | 4.0e-5, 1.1e-5, 3.6e-4, 4.9e-6 (full: 3.5e-6, 9e-6, 1.7e-6, 5.1e-6) | smoke, full | 3, 4 | [Heat in time](validation/record/heat.md#heat-in-time-against-exact-answers) |
| Hauer claw stepped along T³ | Kirchhoff | pass | 5.7e-5 (full: 2.3e-5) | smoke, full | 2, 3 | [Heat in time](validation/record/heat.md#heat-in-time-against-exact-answers) |
| Radiating plate | exact mode; T⁴ balance | pass | 3.7e-9; 2.3e-13 (full: 3e-13, 2.4e-13) | smoke, full | 3, 4 | [Heat in time](validation/record/heat.md#heat-in-time-against-exact-answers) |
| [Kanellopulos 2025](https://doi.org/10.1038/s41378-025-00879-6) SiN strings | exact mode; paper (lumped) | pass | τ₁ 4.7e-10 (full: 2.0e-10); their Eq. 3 16–17% long | smoke, full | 3, 4 | [Heat in time](validation/record/heat.md#heat-in-time-against-exact-answers) |
| Sphere in a medium, through G | exact | pass | 9.7e-4 (full: 1.3e-5) | R/3 | 2, 3 | [Interfaces](validation/record/heat.md#heat-across-interfaces) |
| Nanosphere cooling through G | exact | pass | 1.5e-3 (full: 1.8e-5) | R/3 | 2, 3 | [Interfaces](validation/record/heat.md#heat-across-interfaces) |
| Metal on glass, modulated spot | [Feldman 1999](https://doi.org/10.1068/htrt171) | pass | 1.2e-4 (full: 2.4e-6) | 0.2 µm, prisms | 2, 3 | [Interfaces](validation/record/heat.md#heat-across-interfaces) |
| Silicon k of films and wires, phonon model (experimental) | measured | open | 17 of 24 points within 20–25% (gray term: 2); films below 250 nm at 300 K 0.66–0.83 of measured | — | — | [Silicon conductivity of films and wires](validation/record/photothermal-forces-and-thermo-optics.md#silicon-conductivity-of-films-and-wires) |
| **Nanoparticles heated by light** | | | | | | |
| Sphere in a plane wave, also on a substrate | Mie | pass | 2.2e-3; 9e-5 (full: 1.0e-4, 9.0e-5) | 0.3 R | 3, 4 | [Plane wave](validation/record/nanoparticles-heated-by-light.md#a-particle-in-a-plane-wave) |
| [Barella 2021](https://doi.org/10.1021/acsnano.0c06185): gold on glass, sapphire | paper's FEM | explained | ratio 1.108 (theirs 1.118) with their ESI's glass and contact, lit through the substrate, I in the water; each σ_abs 0.83-0.84 of theirs (their gold and normalization not stated) | smoke | 3 | [Plane wave](validation/record/nanoparticles-heated-by-light.md#a-particle-in-a-plane-wave) |
| [Setoura 2013](https://doi.org/10.1021/nn402863s): half-embedded gold sphere | exact | pass | 6.4e-5 (full: 6.1e-6) | 0.3 a | 3, 4 | [Setoura](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-on-a-substrate-under-cw-light) |
| [Setoura 2013](https://doi.org/10.1021/nn402863s) Table 1: k_eff | paper's model; measured | explained | their model a separated sphere in 2-D | 0.3 a | 3 | [Setoura](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-on-a-substrate-under-cw-light) |
| [Baffou 2011](https://doi.org/10.1103/PhysRevB.84.035415): gold sphere in water | Mie; monopole; exact | pass | 7e-5; 6e-6; 6e-5; Γ 1.3e-3 (full: 6.3e-5, 3.5e-10, 2.8e-7, 5.3e-6) | 0.3 R | 3, 4 | [Baffou](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-in-water-the-chain) |
| Baffou Figs. 2, 6, 7e; [Hu & Hartland](https://doi.org/10.1021/jp020581+); [Ekici](https://doi.org/10.1088/0022-3727/41/18/185501) | paper's model | not reproduced | explained but Fig. 7e at low G, not reproduced: Fig. 6 3%; τ 2%; Ekici 13.7% (13.5%); Fig. 7e −36% to +18%, G ≥ 400 their coarse grid | — | — | [Baffou](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-in-water-the-chain) |
| [Zograf 2017](https://doi.org/10.1021/acs.nanolett.7b00183): silicon sphere over air | Mie; monopole | pass | 1.6e-3; 7e-7 (full: 1.8e-4, 3.0e-9) | 0.3 R | 3, 4 | [Zograf](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-glass-on-and-off-resonance) |
| [Zograf 2017](https://doi.org/10.1021/acs.nanolett.7b00183) Fig. 6b: silicon, gold on glass | paper's model | open | peaks −14%, −8% (positions within 0.1 nm); gold −4.9% | 0.3 R | 3 | [Zograf](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-glass-on-and-off-resonance) |
| [Fiedler 2025](https://doi.org/10.1021/acsphotonics.5c01417): membrane | radial law | pass | 4e-8 (full: 3.9e-8) | a/2 | 3, 4 | [Fiedler](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-a-membrane-the-contact) |
| [Fiedler 2025](https://doi.org/10.1021/acsphotonics.5c01417): rise against the contact | paper's model | explained | their area is the depth sunk: 668, 452 K (670, 450) | a/2 | 3, 4 | [Fiedler](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-a-membrane-the-contact) |
| [Rouxel 2020](https://doi.org/10.1021/acs.jpcc.0c04709): gold disks on sapphire | exact; two routes | pass | 6.4e-5; 1.5e-5 (full: 3.6e-8, 1.2e-5) | D/8 | 3 | [Rouxel](validation/record/nanoparticles-heated-by-light.md#gold-disks-on-sapphire-cooling-through-g) |
| [Rouxel 2020](https://doi.org/10.1021/acs.jpcc.0c04709) Fig. 4c, d | paper's FEM | pass | 2.5%, 1.1% (the reading) | D/8 | 3 | [Rouxel](validation/record/nanoparticles-heated-by-light.md#gold-disks-on-sapphire-cooling-through-g) |
| [Panais 2023](https://doi.org/10.1021/acs.jpclett.3c00653): gold disk on silica, train | exact; two routes | pass | 2.8e-7; 1.2e-5 (full: 2.2e-11, 5.1e-6) | D/8 | 3 | [Panais 2023](validation/record/nanoparticles-heated-by-light.md#a-gold-disk-on-a-silica-membrane-under-a-pulse-train) |
| [Panais 2023](https://doi.org/10.1021/acs.jpclett.3c00653) Fig. 3 | paper's FEM | explained | \|h̃\| 4.8%, ΔT' 2.9%; their DC term counted twice | D/8 | 3 | [Panais 2023](validation/record/nanoparticles-heated-by-light.md#a-gold-disk-on-a-silica-membrane-under-a-pulse-train) |
| [Panais 2024](https://doi.org/10.1039/d4nr01060d): gold disk on Si₃N₄ | exact; two routes | pass | 4.2e-4; 1.5e-5 (full: 6.3e-5, 9.2e-7) | D/8 | 3, 4 | [Panais 2024](validation/record/nanoparticles-heated-by-light.md#a-gold-disk-on-15-and-50-nm-silicon-nitride) |
| [Panais 2024](https://doi.org/10.1039/d4nr01060d) Fig. 3 | paper's FEM | explained | one pulse 1.9%, Q_max 3.7%, ΔT' −4%; DC term as 2023 | D/8 | 3 | [Panais 2024](validation/record/nanoparticles-heated-by-light.md#a-gold-disk-on-15-and-50-nm-silicon-nitride) |
| [Park 2012](https://doi.org/10.1021/jp308130d): gold rod through G | exact; two routes | pass | 1.4e-4; 8e-5 (full: 5.6e-6, 2.6e-5) | r/2 | 3 | [Park](validation/record/nanoparticles-heated-by-light.md#a-gold-rod-on-quartz-in-air) |
| [Park 2012](https://doi.org/10.1021/jp308130d) Fig. 8a: τ in air | paper's model | explained | τ −16%: their thin-shell Eq. 3 | r/2 | 3 | [Park](validation/record/nanoparticles-heated-by-light.md#a-gold-rod-on-quartz-in-air) |
| [Duh 2020](https://doi.org/10.1038/s41467-020-17846-6): silicon block cooling | two routes | pass | 2.8e-7 (full: 5.9e-7) | H/3 | 3 | [Duh](validation/record/nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz) |
| [Duh 2020](https://doi.org/10.1038/s41467-020-17846-6): blocks under CW light | two routes | pass | 3.6e-4 (full: 6.0e-4) | H/3 | 3 | [Duh](validation/record/nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz) |
| [Duh 2020](https://doi.org/10.1038/s41467-020-17846-6) Fig. 3e-g | paper's FEM | explained | within 9%; 11.5% at 170 nm (full) | H/3 | 3 | [Duh](validation/record/nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz) |
| [Duh 2020](https://doi.org/10.1038/s41467-020-17846-6) Fig. 4b | paper's FEM | not reproduced | on their substrate, fused quartz (their n 1.46, Table 1's k, ref. 45): 34 K at most off (full); crystalline quartz 18 K | H/3 | 3 | [Duh](validation/record/nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz) |
| **Photothermal forces and thermo-optics** | | | | | | |
| Photothermal force: modal identity, thermal-mode sum | exact | pass | 1e-6; 1e-4 | — | 2 | [The photothermal force](validation/record/photothermal-forces-and-thermo-optics.md#the-photothermal-force-and-its-backaction-against-exact-answers) |
| Thermoelastic damping, three beams | [Lifshitz–Roukes 2000](https://doi.org/10.1103/PhysRevB.61.5600) | pass | Q⁻¹ +5.9%, −1.8%, −2.3%, converged | smoke, full | 3 | [The photothermal force](validation/record/photothermal-forces-and-thermo-optics.md#the-photothermal-force-and-its-backaction-against-exact-answers) |
| Backaction formulas | closed forms | pass | radiation pressure 1e-12; photothermal limit 1e-2 | — | — | [The photothermal force](validation/record/photothermal-forces-and-thermo-optics.md#the-photothermal-force-and-its-backaction-against-exact-answers) |
| [Jansen 2026](https://doi.org/10.1021/acsphotonics.5c03092) zipper, photothermal damping | group's earlier model (cross-check); paper | pass | τ_k 0.1%; F_k 0.99; \|Ωτ_eff\| −0.2%, −0.3%; δΓ_pt +2.2%, +3.2%; thermo-optic shift per W 5e-4; g0 at A = +1 +2.0% (Table S3) | smoke, medium | 2 | [Jansen 2026 zipper](validation/record/photothermal-forces-and-thermo-optics.md#jansen-2026-zipper) |
| [Primo 2021](https://doi.org/10.1063/5.0055201) disk, photothermal force | paper's simulation (Zenodo) | pass | Im f_pt +2.5%, volume −1.2%, surface −0.8%; Fig. 2b's convergence; G_θ,1 +3.2% | smoke, medium | 2 | [Primo 2021 disk](validation/record/photothermal-forces-and-thermo-optics.md#primo-2021-disk) |
| [Primo 2021](https://doi.org/10.1063/5.0055201) disk, first thermal time | paper's simulation | explained | τ_1 +12%: most likely the pedestal, a cylinder for the paper's arc | smoke, medium | 2 | [Primo 2021 disk](validation/record/photothermal-forces-and-thermo-optics.md#primo-2021-disk) |
| [Ortiz 2024](https://doi.org/10.1103/PhysRevA.109.023504) crystal, static heating in air | paper's simulation (script) | pass | deformation −2.2%, optical shift +8.2% per peak T; \|g0\| / x_zpf +5.5% (smoke +6.0%) | smoke, medium | 2 | [Ortiz 2024 crystal](validation/record/photothermal-forces-and-thermo-optics.md#ortiz-2024-crystal) |
| [Ortiz 2024](https://doi.org/10.1103/PhysRevA.109.023504) crystal, g0 as published | paper (Table I) | explained | +41%: the paper's mass counts its half model twice | smoke, medium | 2 | [Ortiz 2024 crystal](validation/record/photothermal-forces-and-thermo-optics.md#ortiz-2024-crystal) |
| [Burek 2016](https://doi.org/10.1364/OPTICA.3.001404) diamond crystal | paper's simulation | pass | f_o −0.50%; flapping mode −1.8%, g0 −3.4%; swelling mode −1.4%, g0 +8.2% (full) | smoke, medium | 2 | [Burek 2016 diamond crystal](validation/record/photothermal-forces-and-thermo-optics.md#burek-2016-diamond-crystal) |
| [Ortiz 2024](https://doi.org/10.1103/PhysRevA.109.023504) diamond crystal, static heating | paper (Fig. 7) | pass | per peak T, on a beam as long past its holes as their silicon one: deformation −0.6% (full); shift per unit optical frequency +0.6% against their tangent at 293.15 K | smoke, full | 2 | [Burek 2016 diamond crystal](validation/record/photothermal-forces-and-thermo-optics.md#burek-2016-diamond-crystal) |
| [Hauer 2019](https://doi.org/10.1103/PhysRevA.99.053803) claw, k and C_p as T³ | paper's simulation | pass | T_f +5.2%, +3.5%; τ +23% (within 25%); Newton = Kirchhoff to 4.5e-6 | 0.06, 0.03 µm | 2, 3 | [Hauer 2019 claw](validation/record/photothermal-forces-and-thermo-optics.md#hauer-2019-claw) |
| [Carmon 2004](https://doi.org/10.1364/OPEX.12.004742), bistability and the scan | paper (lumped model) | pass | Eq. 5 to 1.1e-4; the text's triplet at Q 1.2e5, not 5e5; the jump +1.0% | — | — | [Carmon 2004](validation/record/photothermal-forces-and-thermo-optics.md#carmon-2004-bistability-and-the-thermal-triangle) |
| [Eichenfield 2009](https://doi.org/10.1038/nature08061) zipper, heat | the SI's FEM | explained | R_th −5.5%, γ_th ×1.9 with holes; as the SI's solid beams +5.4%, +5.8% | 0.12, 0.06 µm | 2 | [Eichenfield 2009 zipper: heat](validation/record/photothermal-forces-and-thermo-optics.md#eichenfield-2009-zipper-heat) |
| [Schneider 2019](https://doi.org/10.1364/OPTICA.6.000577) beam, R_th | the SI | not reproduced | 0.30 of the SI's at its stated geometry; the SI's own model (Fig. S3: 36 µm from the heated face, in air) 0.25, or 0.50 with all the power into the half modelled, its temperature profile matching ours; the last factor 2 unexplained | smoke | 2 | [Schneider 2019 beam](validation/record/photothermal-forces-and-thermo-optics.md#schneider-2019-beam) |
| **Piezoelectric devices** | | | | | | |
| [Arrangoiz-Arriola 2018](https://doi.org/10.1103/PhysRevX.8.031007) mirror cell and cavity | paper (FEM) | pass | gap 0.4%, 1.9%; f 0.5%; g at their mode's share in the defect 2.55 MHz against 2.2 (+16%; unscaled 3.7: ours 0.79 in the defect, theirs 0.37); block 0.68–0.72 µm at full: shares 0.36–0.83, the scaled g within 1% | fine; medium | 3; 2 | [Arrangoiz-Arriola 2018](validation/record/piezoelectric-devices.md#arrangoiz-arriola-2018-the-mirror-cell-and-the-defect-cavity) |
| [Stockill 2022](https://doi.org/10.1038/s41467-022-34338-x) GaP on MoRe | paper | open | C, f pass; k² open: C 15%, f 4.7%; k² 8.4 times their curve's (their quoted 1.59e-6 is a linewidth), converged | medium | 3 | [Stockill 2022](validation/record/piezoelectric-devices.md#stockill-2022-gap-on-a-more-resonator) |
| [Weaver 2024](https://doi.org/10.1038/s41565-023-01515-y) block; beam | measured | not reproduced | block passes at −30° (15 nm MoRe on its walls, fitted); beam not reproduced (a known difference): the cavity's mode 7% high (converged: the OMC's own, not the mesh), 0.33 GHz above the block's, mixing begun: block −2.2%; beam f +7.1%, g0 +28% | smoke | 2 | [Weaver 2024](validation/record/piezoelectric-devices.md#weaver-2024-the-linbo3-block-on-more) |
| [Bochmann 2013](https://doi.org/10.1038/nphys2748) AlN beam | paper | pass | Al fitted: modes 0.05–0.4% with L_e fitted (50 µm; Fig. 1a ≈52); C +20%; tuning 1.39 times | full | 2 | [Bochmann 2013](validation/record/piezoelectric-devices.md#bochmann-2013-aln-beam-with-a-sandwich-electrode) |
| [Chiappina 2023](https://doi.org/10.1364/OE.493532) cells, shield, piezo box | paper (FEM) | pass | cells 0.1–2.1%; box f 2.7%, g_pe 7–11%; transducer √Σg² 3.9%, 0.9% (the IDT mode 130 MHz above the OMC: the best g_om·g_pe 2.5× below theirs) | fine; medium | 3; 2 | [Chiappina 2023](validation/record/piezoelectric-devices.md#chiappina-2023-linbo3-on-silicon-a-piezo-box) |
| [Mirhosseini 2020](https://doi.org/10.1038/s41586-020-3038-6) OMC and cells | paper (FEM) | open | pass but one band edge: cells as computed 0.1–1.5%, the modified cell's band 2 bottom 4.8%; OMC f 2.5%, 1.5%; √Σg_om² −9% | fine; medium | 3; 2 | [Mirhosseini 2020](validation/record/piezoelectric-devices.md#mirhosseini-2020-the-silicon-omc-of-an-aln-on-soi-transducer) |
| [Jiang 2019](https://doi.org/10.1364/OPTICA.6.000845), [2020](https://doi.org/10.1038/s41467-020-14863-3), [Dahmani 2020](https://doi.org/10.1103/PhysRevApplied.13.024069) | papers (FEM) | open | cell, optics, g0, IDT pass; shield, 2020 cell open: gap 1.9%, 1.1%; optics 0.4%; g0 1.5% (and the angle sweep); IDT k² 4.6%; shield 13% (without the Al 3.6%, full); 2020 cell × 0.93: bands 1.3%, 2.1%, window's lower edge +3.7%, L1 crossing +7% (full) | fine; smoke (cavity); full (2020 cell) | 3; 2 | [Jiang 2019 and 2020](validation/record/piezoelectric-devices.md#jiang-2019-and-2020-linbo3-nanobeams-and-dahmani-2020s-idt) |
| [Shao 2019](https://doi.org/10.1364/OPTICA.6.001498) Δn, Table S1 | paper's simulation | open | MB, PE pass; EO open: with their n_eff⁵: MB 1.6%, PE 18%, total 18%, EO 1.47 times; with ours (n_eff n_mat⁴) EO 2.2 times | 0.06 µm | 3 | [Shao 2019](validation/record/piezoelectric-devices.md#shao-2019-δn-of-a-linbo3-acousto-optic-modulator) |
| [Sarabalis 2020](https://doi.org/10.1063/5.0012288) k² against the angle | paper (FEM) | open | full, by the sum rule: peak 11% low, 1.2° from theirs; within 24% from −90° to +10°; +15° to +35° 0.075–0.10% where theirs falls to 0 (the sapphire's c14 mixes Rayleigh and SH) | medium | 3 | [Sarabalis 2020](validation/record/piezoelectric-devices.md#sarabalis-2020-k²-of-an-idt-on-linbo3-on-sapphire-against-the-angle) |
| [Han 2016](https://doi.org/10.1103/PhysRevLett.117.123603), [Chu 2017](https://doi.org/10.1126/science.aao1511) HBARs | papers | pass | g 3.4%, 1.5e-5; FSR 1.3e-4, 0.6% | prisms | 4 | [Han 2016 and Chu 2017](validation/record/piezoelectric-devices.md#han-2016-and-chu-2017-bulk-acoustic-resonators) |
| **Meshing** | | | | | | |
| Mesh presets | finer meshes | pass | smoke: 0.1% in frequencies, about 0.5% in g0 | smoke, medium | 2, 3 | [Mesh targets](validation/record/meshing-and-pml.md#mesh-targets) |
| **Inverse design** | | | | | | |
| Pixel model gradients | finite differences | pass | within 1e-5 (eigenvalue), 1e-4 (functional of a mode) | 5 nm pixels | — | [The pixel model and its gradients](validation/record/inverse-design.md#the-pixel-model-and-its-gradients) |
| Pixel model, a cantilever strip | Euler-Bernoulli | pass | 0.993 x | 25 nm pixels | — | [The pixel model and its gradients](validation/record/inverse-design.md#the-pixel-model-and-its-gradients) |
| Optimizers MMA and GCMMA | Svanberg's toy problem | pass | 2e-4 | — | — | [The optimizers](validation/record/inverse-design.md#the-optimizers) |
| Outline of a pixel design | an exact shape | pass | within 1 nm; the area as Shapely's | 5 nm pixels | — | [The outline of a pixel design](validation/record/inverse-design.md#the-outline-of-a-pixel-design) |

## Open

Gathered from the sections; each item is also marked in its section. Grouped by what could still settle it:
data that is missing, or nothing more from this side.

**Missing data**: what the comparison lacks and no run here can supply. These stay open until new/more data explains
them.

- **Hui 2026 microbridges**: 29% (50 µm) to 46% (170 µm) below the measurement with the oxide edge's taper
  measured in their SEM, the mesh converged; a 3.5 µm taper fits them, where the cantilevers ask for 5.4
  ([Hui 2026 cantilevers and microbridges](validation/record/heat.md#hui-2026-cantilevers-and-microbridges)). Missing: the oxide edge
  in their FEM of the bridges.
- **Piezoelectric devices**, the geometry each paper leaves out: Arrangoiz-Arriola's gates and mirror block (the
  last 15% of g; the block's width sets how localized the mode is), Bochmann's
  Al films (fitted) and its film's e31 (tuning), how Jiang 2019 modelled the shield's Al, Jiang 2020's own IDT,
  Mirhosseini's OMC lattice taper (it sets how g_om is shared between two breathing modes, not their √Σg²); the cell
  behind Jiang 2020's Supp. Fig. 1 (7% lower in frequency than the 2019 design, like the gap of Jiang 2019's own Fig.
  4); Shao's remaining factor of about 1.45 in EO on every mode, with their own n_eff⁵ (TE and TM alike, so their e or
  ε rather than r, a guess); the sign of
  LiNbO3's p14 and p41 between Krupych and [Andrushchak](https://doi.org/10.1063/1.3238507); Sarabalis's sapphire (the zero near +24° needs no c14,
  which mixes SH into the Rayleigh wave) ([Piezoelectric devices](validation/record/piezoelectric-devices.md)).
- **Weaver 2024, the Si's thickness**: Table S1's 220 nm puts the OMC's mode at 179 THz against 193.1 measured; the
  SEMs agree with the rest of Table S1 in the plane, and about 166 nm of Si (160 at room temperature) would explain
  it. Missing: the thickness of the Si in the fabricated beam, or the one in their finite-element model
  ([Weaver 2024](validation/record/piezoelectric-devices.md#weaver-2024-the-linbo3-block-on-more)).
- **Fiedler 2025, small contacts**: their 670 K at 3 nm² as a flat contact is 4.5 times below ours; read as the sphere
  sunk, it matches with 62 K more, as from a membrane twice as wide as stated. Missing: how their contact was
  modelled (flat or sunk) and the membrane's size
  ([A silicon sphere on a membrane: the contact](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-a-membrane-the-contact)).
- **La Gala 2022 sliced nanobeams**: the stress comes from the buried oxide.
  Missing: the undercut of those chips, which fixes the oxide stress, and why the 10 µm notch's two modes ask for
  different stresses ([La Gala 2022](validation/record/nanobeams-and-disks.md#la-gala-2022-sliced-nanobeams-on-notches)).
- **Zograf 2017 Fig. 6b**: their silicon heats 14% and 8% more than ours at the two resonances and about 10% more
  between them; neither a lossier silicon nor a common factor fits both
  ([A silicon sphere on glass](validation/record/nanoparticles-heated-by-light.md#a-silicon-sphere-on-glass-on-and-off-resonance)). Missing: silicon's ε as they used
  it.

**Known differences with papers.** Our code passes its exact checks in each; what the paper would need, and what was
ruled out, is in its section, which stays open. Nothing more to do from this side unless more of their data turns
up.

- **Chan 2012 cavity**: MB and PE add here and in the group's earlier model, and partly cancel in the paper. Our sign is
  right (Balram 2014), and no taper or orientation flips MB; most likely the paper's sign of MB, which Chan's thesis
  has opposite PE in all three of its designs ([Chan 2012 cavity: why MB and PE add](validation/record/nanobeams-and-disks.md#chan-2012-cavity-why-mb-and-pe-add),
  [Balram 2014 GaAs disk](validation/record/nanobeams-and-disks.md#balram-2014-gaas-disk)).
- **Chan 2009 zipper**: what the paper's model had that its text does not. Thinner rails (75 nm for 150) are the
  best single change, but no one dimension, with the stress and Y fitted, fits all of Table 1 within 5%: the model
  differed in two things or more
  ([Chan 2009 zipper: the cross-section and the labels](validation/record/zippers.md#chan-2009-zipper-the-cross-section-and-the-labels)).
- **Bereyhi 2022 tree**: the effective mass of the 175 kHz mode, 295 pg for the table's 565
  ([Bereyhi 2022 tree](validation/record/stressed-strings-and-films.md#bereyhi-2022-tree)).
- **Ortiz 2024 crystal**: the last 8% of the thermo-optic slope, and the paper's optical normalization by
  \|Ex + Ey + Ez\|² ([Ortiz 2024 crystal](validation/record/photothermal-forces-and-thermo-optics.md#ortiz-2024-crystal)).
- **Hauer 2019 claw**: τ 23% long and T_f 4–5% high, as if the paper's path to the bath were about 10% shorter
  ([Hauer 2019 claw](validation/record/photothermal-forces-and-thermo-optics.md#hauer-2019-claw)).
- **Schneider 2019 beam**: the SI's R_th is twice what its own model (Fig. S3) gives with all the power into the
  half modelled, and 4.6 times what the device gives. The model holds the whole 36 µm of beam on one side of the
  heated plane; the last factor 2 is not in the SI ([Schneider 2019 beam](validation/record/photothermal-forces-and-thermo-optics.md#schneider-2019-beam)).
- **Weaver 2024 beam**: the cavity's breathing mode is 7% above Weaver's 5.043 GHz hybrid, converged in the mesh (smoke
  to medium, orders 2 and 3, within 0.06%) and the OMC's own (the block moves it 0.1%), with the SEMs' holes and Chan's
  taper fitted to them; g0 passes (+28%). The Si's thickness, the one difference known, moves it under 1%. What they
  built or modelled differently is not in the papers ([Weaver 2024](validation/record/piezoelectric-devices.md#weaver-2024-the-linbo3-block-on-more)).
- **Baffou 2011 Fig. 7e**: the rows G ≤ 300 MW/(m² K), 20-42% below the exact Γ, which their own scheme does not
  give, nor the particle's own CW rise as the denominator, nor a run stopped before the water's peak; the 300 row
  repeats the 250 row ([A gold sphere in water: the chain](validation/record/nanoparticles-heated-by-light.md#a-gold-sphere-in-water-the-chain)).
- **Duh 2020 Fig. 4b**: the paper puts the blocks on fused quartz (its FDTD's n 1.46, Table 1's k from 1.29, ref.
  45 on non-crystalline solids), and on it the block cools slower than their curve; it cools as on crystalline
  quartz, as their caption's "~1 ns" and Table 1's ρ 2648 have it
  ([A silicon nanoblock cooling on quartz](validation/record/nanoparticles-heated-by-light.md#a-silicon-nanoblock-cooling-on-quartz)).
- **Barella 2021**: sapphire over glass is theirs within 1% (1.108 against 1.118) with their ESI's glass and contact,
  lit through the substrate with I in the water; each σ_abs stays 0.83-0.84 of theirs, and their Fig. S6 is not ours
  times any illumination factor nor with one gold fitted: their CST gold and normalization are not stated
  ([A particle in a plane wave](validation/record/nanoparticles-heated-by-light.md#a-particle-in-a-plane-wave)).
- **The PML's mesh for Q and for mechanics**: `pml_resolution` takes either physics, but only g0's dissipative
  coupling warns on it (1.5). Q took far less of a coarse PML mesh (TE₃ 2e-4 at 3.2; TM₇ 1.2e-2 at 5.0 and 7.3e-2
  at 6.6), so a mode-solve warning needs its own, looser limit; the mechanical PML has no data
  ([Complex coupling: what g_κ needs](validation/record/exact-answers.md#complex-coupling-what-g_κ-needs)).

**Model questions**, settled by work on the model:

- **Silicon conductivity, phonon model** (experimental, not used by `Silicon`): films of 74–250 nm at 300 K 17–34% below
  [Ju & Goodson](https://doi.org/10.1063/1.123994)'s, and the SOI wire of [Bourgeois et
  al.](https://doi.org/10.1063/1.2400093) at 1.5–4 K six times above the diffuse Casimir value ([Silicon conductivity of
  films and wires](validation/record/photothermal-forces-and-thermo-optics.md#silicon-conductivity-of-films-and-wires)).

**Checks not done**, named in their sections:

- Unterreithmeier 2010: the measured points of Fig. 2, and the absolute Q
  ([Unterreithmeier 2010 strings](validation/record/stressed-strings-and-films.md#unterreithmeier-2010-strings)).
- Reinhardt 2016: the three smaller trampolines, and the 44 nm device
  ([Reinhardt 2016 trampoline](validation/record/stressed-strings-and-films.md#reinhardt-2016-trampoline)).
- Bereyhi 2022: the Q of the other eight modes, and the paper's other trees
  ([Bereyhi 2022 tree](validation/record/stressed-strings-and-films.md#bereyhi-2022-tree)).
- Chen 2026: the group's earlier model with the 32.5 nm fillet; fine on a snowflake cavity
  ([Chen 2026 on the default mesh](validation/record/snowflake-c-hole-cavities-and-cells.md#chen-2026-on-the-default-mesh),
  [The mesh targets, calibrated](validation/record/meshing-and-pml.md#the-mesh-targets-calibrated)).
- C-hole mirror cells: the optical bands on a finer mesh
  ([C-hole mirror cells: optical bands at X](validation/record/snowflake-c-hole-cavities-and-cells.md#c-hole-mirror-cells-optical-bands-at-x)).
- Safavi-Naeini 2014: the design paper's isotropic silicon
  ([Safavi-Naeini 2014 crystal at full level](validation/record/snowflake-c-hole-cavities-and-cells.md#safavi-naeini-2014-crystal-at-full-level)).
- Mechanical ports ([Ports](validation/record/exact-answers.md#ports-a-straight-waveguide-and-the-chan-2012-cavitys-transmission)).
- Primo 2021: the pedestal's arc and the substrate; g0 on oblique mirror planes, so that the Primo disk compares f_pt /
  ħG_x and not f_pt x_zpf ([Primo 2021 disk](validation/record/photothermal-forces-and-thermo-optics.md#primo-2021-disk)).
- Photothermal forces: the per-mode comparison with the group's earlier files of June 2025
  ([Jansen 2026 zipper](validation/record/photothermal-forces-and-thermo-optics.md#jansen-2026-zipper)).
- Heat from two-photon absorption: an \|E\|⁴ source (Primo SI eq. S41), to check against Primo's 20 MHz/fJ for
  their disk ([Primo 2021 disk](validation/record/photothermal-forces-and-thermo-optics.md#primo-2021-disk)). Free-carrier absorption only as a shape with a given size:
  carrier diffusion and surface recombination set the size, and the papers fit it ([Navarro-Urrios
  2017](https://doi.org/10.1038/ncomms14965), [Pernice 2011](https://doi.org/10.1364/OE.19.003290)).


## Computers and terms

**Computers.** Python 3.13.18 and NGSolve 6.2.2608 on all of them. A section that names no computer ran on the
office desktop.

| name | what | solver, threads unless stated |
| --- | --- | --- |
| office desktop | Windows 10, 17 GB | MKL 2026.2.0 PARDISO, 4 (2 in the sections of 6 November) |
| MacBook | M4 Pro, 24 GB, macOS 27.2 | Apple Accelerate, 8 (UMFPACK and SciPy before 12 November) |
| a workstation | shared simulation computer, 68 GB | MKL PARDISO, 64 |
| a workstation | simulation computer, 274 GB; GeForce RTX 3080, 10 GB | MKL PARDISO, 32, factorizations limited to 205 GB |

**Terms used throughout.**

- **smoke, medium, fine**: the mesh presets (`mesh.preset`). "Full level" of a benchmark is medium unless stated.
- **grading 0.6**: netgen's grading, for its default 0.3. **radius / n**: elements of that size along the rounded
  corners (`curvature_safety` n). **The floor**: the smallest element size beyond the core of a
  snowflake cavity, from the group's earlier models (`Coarsening(curvature_floor=...)`). **The default mesh** of
  `snowflake.cavity` since 13 November: radius / 3 in the core, the floor beyond, grading 0.6.
- **type1**: HCurl of Nédélec's first kind (Nédélec, [Numer. Math. 35, 315 (1980)](https://doi.org/10.1007/BF01396415))
  for the optics (the same curl space, 0.67 times the unknowns, half the memory). Only in validation scripts; "full
  space" is the package's second-order HCurl.
- **g0**: of the main mechanical mode, MB (moving boundary, volume form unless "surface form") plus PE
  (photoelastic). **√Σg0²**: over every mechanical mode within 200 MHz of the main one.
- **The group's graded, beam25, beam18**: the meshes of the group's earlier models of the snowflake cavities, coarse to
  fine.
- Differences are phofo_sim minus the reference.
