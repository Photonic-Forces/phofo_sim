Validation
==========

Every part of the package is compared with something whose answer is known: an exact solution, the same problem
in other code, a published simulation, one of the group's earlier models, or a measurement. This page says how that
is done and where each comparison stands.

The tables on this page are taken from the :doc:`validation record <validation/record>` when the site is built, so
their numbers are the record's. The record has every run behind them, with its date, computer and command.
:doc:`Benchmark data <validation/benchmark_data>` says where each reference value was read.

.. toctree::
   :hidden:

   The record <validation/record>
   Benchmark data <validation/benchmark_data>

What the results are compared with
----------------------------------

Four kinds of reference, the exact ones first:

**Exact answers.** The Mie resonances of a sphere, the standing waves of an elastic box, a beam under tension, a
heated bar. They have no geometry to reconstruct and no material to guess, so they test the equations and the code
alone (:doc:`Explaining FEM <equations>`). The error falls as the mesh is refined, for the elastic box from 1.6e-5
at the coarse level to 1.1e-7 at the fine one, and most of these cases agree to 1e-3 or better.

**The same problem in other code.** The group's earlier NGSolve code, omc_ngs, on the same mesh, and one structure
built in two ways. These must agree to rounding, or to what the mesh allows.

**Published simulations and measurements.** The reference values are read from the papers, each with its place in
the paper (:doc:`Benchmark data <validation/benchmark_data>`, which also marks a value as design, measured on a
device, simulated, read off a figure or derived). Few papers state every input: a fillet radius, the orientation of
the crystal, a taper or a film stress is often missing, and is then reconstructed. The record says what is
reconstructed for each device. So the tolerances here are a few percent, and a difference from a paper is not by
itself an error of the code: it is followed until its cause is found, or listed as open.

**The group's earlier models** of the same devices, beside the paper. They share the geometry and the materials, so
they agree far closer than a paper can (0.02% in the optical frequency and 0.1% in g0 for the Chen 2026 cavity),
and they tell a difference of the model from a difference of the inputs. They are cross-checks only: no benchmark
passes or fails on them. In the tables below they have rows of their own, or stand beside the paper, marked
"cross-check". There, "pass" means that the two codes agree, not that the paper's result is reproduced.

How a comparison is run and kept
--------------------------------

**Benchmarks in the package.** Each case of :mod:`phofo_sim.benchmarks` is a module with a ``run`` function, which
solves the case and returns a :class:`~phofo_sim.benchmarks.BenchmarkReport`: each compared quantity with our
value, the reference, the tolerance and whether it passed.

.. code-block:: python

    from phofo_sim.benchmarks import mie_sphere

    report = mie_sphere.run()  # at the level "smoke"
    print(report.table())
    report.passed

A benchmark runs at two levels. "smoke" is coarse and takes seconds to a minute on an office computer; "full" is
finer, has tighter tolerances, and for the larger devices needs a simulation computer. The reference values and the
tolerances of both levels are in ``phofo_sim/benchmarks/references.toml``
(:func:`~phofo_sim.benchmarks.references`).

**Tests.** ``python -m pytest`` runs the fast benchmarks at smoke level with the other tests, so a change to the
code that moves a result beyond its tolerance fails a test. The slower benchmarks run with
``python -m pytest -m slow``, and the ones that take minutes are in ``tests/manual/`` and
run when named.

**Scripts for the larger runs.** Convergence studies, full levels and the studies of one device are scripts in
``validation/``, one folder per study, most of them for a simulation computer; ``validation/README.md`` lists them
by the section of the record they belong to. Run them from the repository root, e.g.
``python validation/film/run_reinhardt2016_trampoline.py``. Each writes its output to
``validation/<study>/results/``, in a file whose name gives the study, the arguments, the computer and the date,
and which starts with the computer and the commit of the code.

**The record.** :doc:`validation/record` (``VALIDATION.md``) has the contents, the summary and what is open; its
sections are in ``validation/record``, one file per topic, with one heading per benchmark, which starts with its
result. Under it are the runs behind that result, newest first, each starting with the date, the computer and the
command: a number in the record can be run again. A change to the code that alters a result is also in
``CHANGELOG.md``.

Where it stands
---------------

Each comparison has one of four statuses:

- *pass*: within the tolerance, or within what the reference can tell;
- *explained*: outside it, with the most likely cause given;
- *open*: outside it, and the cause not found;
- *not reproduced*: the reference's numbers do not follow from what it states.

The number of comparisons with each status, by group:

.. include:: validation/summary/counts.md
   :parser: myst_parser.sphinx_

In the tables below a difference is phofo_sim minus the reference; f_o and f_m are the optical and the mechanical
frequency, m_eff the effective mass, D_Q the dilution factor, MB and PE the moving-boundary and the photoelastic
part of g0. "smoke" and "full" are the levels. The name of a paper leads to the paper itself, and the last column
to the section of the record. The :doc:`index of the benchmark data <validation/benchmark_data>` lists every
paper with what it publishes of its geometry, which decides how strict its benchmark can be.

Exact answers
~~~~~~~~~~~~~

Every equation of the package against a case it must get right. The optics has the Mie sphere, with the radiative Q
that tests the open boundary, and the Bloch bands of a hollow waveguide. The mechanics has the elastic box. The
coupling g0 has the sphere under a dilation, for both forms of the moving-boundary term and for the photoelastic
term. A stressed film released has the string, the cantilever and the periodic strip against the beam under
tension, and the thin-film model the ribbon, the plate and the membrane. Driven responses have a dipole in free
space, and ports a straight waveguide. All pass.

.. include:: validation/summary/exact-answers.md
   :parser: myst_parser.sphinx_

Code against code
~~~~~~~~~~~~~~~~~

phofo_sim replaces omc_ngs. On the same mesh the two give the same modes to 1e-14 and the same g0 to 3e-10. A
structure drawn as a general slab (:mod:`phofo_sim.geom.slab`) gives the modes of the dedicated builder, and one
read from a GDS layout those of the fabrication design file.

.. include:: validation/summary/code-against-code.md
   :parser: myst_parser.sphinx_

Nanobeams and disks
~~~~~~~~~~~~~~~~~~~

The Chan 2012 nanobeam is the reference device of the package: the band gaps of its mirror cell are within 0.6% of
the paper, and its cavity within 0.5% of the group's earlier model in mechanical frequency, effective mass and g0.
Against the paper the frequencies are within 1%, but g0 is 1038 kHz for the paper's 860: here and in that model the
moving-boundary and the photoelastic part add, in the paper they partly cancel. Most likely the paper's
moving-boundary term took the surface normal from the wrong side, which flips that term against the other: with it
flipped, the paper's own values give 1040 kHz. The Balram 2014 disk checks both parts, and their sign, in a second
material, within 1.5%.

The group's sliced nanobeams are compared with measurements too. The measured modes of Leijssen 2017 are met to
0.4% with cubic silicon along [100], the orientation of the group's devices, where isotropic silicon is 13% high.
The beams of La Gala 2022 carry a stress that no file records, and are open.

.. include:: validation/summary/nanobeams-and-disks.md
   :parser: myst_parser.sphinx_

Snowflake C-hole cavities and cells
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The cavities of Chen 2026, Kersul 2023 and Ren 2020 agree with the group's earlier models
on their fine meshes: a few parts in 10⁴ in the optical frequency, a few MHz in the mechanical one and under half a
percent in g0, at smoke level on the default mesh. The differences from the papers each have a likely cause in an
input the paper does not give: for Chen 2026 the fillet of the C-holes, for Ren 2020 the paper's own g0 (a strain
without its ½), for the Safavi-Naeini 2014 crystal the radius of the snowflakes. None of the three is confirmed.

.. include:: validation/summary/snowflake-c-hole-cavities-and-cells.md
   :parser: myst_parser.sphinx_

Zippers
~~~~~~~

The nitride zippers of the first papers are
released from their film stress (:mod:`phofo_sim.mechanics.prestress`): Eichenfield 2009 is within 3.1% in frequency
at its stated stress, and the coupling of Chan 2009 within 9%. The MHz frequencies of Chan 2009 are not reproduced.
They are 8 to 40% high, and the paper's compression mode is below what its stated stiffness, density and length
allow: its rails were most likely thinner than stated.

.. include:: validation/summary/zippers.md
   :parser: myst_parser.sphinx_

Stressed strings and films
~~~~~~~~~~~~~~~~~~~~~~~~~~

The strings of Unterreithmeier 2010, as solids, follow the paper's beam model to 0.04% in frequency and 0.5% in
dilution. The thin-film model (:mod:`phofo_sim.mechanics.film`) is compared on three published high-Q resonators: a
trampoline, a spiderweb and a binary tree. Their frequencies are within 1% of the papers' simulations, and the Q of
the spiderweb and the tree 0.98 of the predicted one. The beams of Iwase 2012, pushed past buckling by their buried
oxide, buckle within 10% of the measured from 30 µm up; the shorter ones come out too high, mostly because the
overhang over the undercut lifts with the beam.

.. include:: validation/summary/stressed-strings-and-films.md
   :parser: myst_parser.sphinx_

Heat
~~~~

The heat equation, static, driven and in time, against exact cases: a heated bar and its thermal modes, a
half-space, a spot, the thermal release of a box and a cooled string, k(T) through Kirchhoff's transform, a
radiating plate, and a sphere cooling through an interface conductance G. The stepper follows the Hauer claw along
k and C_p as T³, and the SiN strings of Kanellopulos 2025 their exact first thermal time. All pass.

.. include:: validation/summary/heat.md
   :parser: myst_parser.sphinx_

Nanoparticles heated by light
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A particle in a plane wave against Mie, then gold and silicon particles on substrates against the papers that heat
them: Baffou 2011, Setoura 2013, Zograf 2017, Fiedler 2025, Rouxel 2020, Panais 2023 and 2024, Park 2012 and Duh
2020. Each passes against its exact answer. Against the papers' own models six differences are explained, and four
are open: Barella 2021's absorption, the low-G rows of Baffou's Fig. 7e, Zograf's Fig. 6b and Duh's Fig. 4b.

.. include:: validation/summary/nanoparticles-heated-by-light.md
   :parser: myst_parser.sphinx_

Photothermal forces and thermo-optics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The photothermal force and the backaction formulas have exact cases, and thermoelastic damping, the same path run
backwards, is within 6% of Lifshitz and Roukes. Against published simulations: the photothermal damping of the
group's zipper (Jansen 2026) is within 3.2% of the paper and its thermal times within 0.1% of the group's earlier model,
the force on the disk of Primo 2021 within 2.5%, and for the crystal of Ortiz 2024 heated in air the deformation
within 2.2% and the optical shift within 8.2%. Burek 2016's diamond crystal passes, and so does Ortiz's heating of
it, on a beam as long past its holes as their silicon one. Carmon 2004's bistability passes. Three differences are explained by the papers' models, and
the thermal resistance of Schneider 2019 does not follow from its stated geometry.

.. include:: validation/summary/photothermal-forces-and-thermo-optics.md
   :parser: myst_parser.sphinx_

Piezoelectric devices
~~~~~~~~~~~~~~~~~~~~~

The piezoelectric equations pass against exact answers (bulk, surface and plate waves, statics, the PZT-4 cube;
see the first table). The devices of published transducers and resonators are compared with the papers' own
simulations and measurements. Chiappina 2023's cells, shield, piezo box and transducer, Arrangoiz-Arriola 2018's
mirror cell and cavity, Bochmann 2013's AlN beam (its Al films fitted) and the bulk acoustic resonators of Han 2016
and Chu 2017 pass. Stockill 2022's k², Mirhosseini 2020's modified cell, Jiang 2020's mirror cell, Shao 2019's
electro-optic term and Sarabalis 2020's k² between +15° and +35° are open. Weaver 2024's block passes, but its
whole beam does not reproduce the measured mode: the optomechanical crystal's own breathing mode is 7% above it.

.. include:: validation/summary/piezoelectric-devices.md
   :parser: myst_parser.sphinx_

Meshing
~~~~~~~

The mesh presets (:func:`phofo_sim.mesh.preset`) are set from convergence runs on the Chan 2012 and Chen 2026
cavities: "smoke" is enough for 0.1% in the frequencies and about 0.5% in g0.

.. include:: validation/summary/meshing.md
   :parser: myst_parser.sphinx_

Inverse design
~~~~~~~~~~~~~~

The gradients of the pixel model in :mod:`phofo_sim.design` agree with finite differences, its optimizers reach the
optimum of Svanberg's test problem, and the outline that a pixel design is modelled on in 3D comes back within 1 nm of
an exact shape. These rows check the code; no optimized device is part of the record.

.. include:: validation/summary/inverse-design.md
   :parser: myst_parser.sphinx_

The record has more that is measured without a pass or a fail: the layers of the PML, the detection of thin
features, the direct solvers, the quadrature and the symmetry of the forms (its sections "Meshing and PML" and
"Solvers, forms and code review").

What the comparisons changed
----------------------------

The comparisons also found errors, in the code and in what it was built on:

- The mass in g0 counted a solid inside the optical PML √5 times. Found on a tethered zipper.
- In NGSolve a PML does not reach the stiffness of a vector H1 field, so the mechanical PML of the earlier code was
  mass without stiffness. phofo_sim uses three scalar fields.
- Mirrored prisms turned a swept PML into a negative medium.
- A film released linearly gave the spiderweb of Shin 2022 0.75 of its published Q: the in-plane displacement of
  its rings was three times too large. :func:`phofo_sim.mechanics.film.release` is geometrically nonlinear by
  default since, and gives 0.98.

What is open
------------

No run is waiting for a simulation computer. The questions that remain, each with what was tried, are in the section
"Open" of the :doc:`record <validation/record>`. The main ones:

- **Chan 2009 zipper**: what the paper's model had that its text does not; no cross-section tried fits all of its
  Table 1 within 5%.
- **La Gala 2022 sliced nanobeams**: the undercut of the chips, which fixes the stress of the oxide.
- **Bereyhi 2022 tree**: the effective mass of one mode, 295 pg for the table's 565.

The same section lists the checks that were not done, such as mechanical ports, heat on periodic cells, and the
elastic constants following the temperature.

Running it
----------

From the root of the repository, in the phofo_sim environment:

.. code-block:: bash

    python -m pytest                    # the fast benchmarks at smoke level, with the other tests
    python -m pytest -m slow            # the slower ones
    python -m pytest tests/manual/test_chan2012_cavity.py

On an office computer keep to the smoke level.
