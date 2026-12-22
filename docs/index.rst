phofo_sim
=========

An open-source Python package for simulating nanophotonic, nanomechanical and optomechanical devices. It solves the 3D
equations by the finite-element method, using the `NGSolve <https://ngsolve.org>`_ finite-element library and its
mesher `Netgen <https://github.com/NGSolve/netgen>`_. It was originally developed in the `Photonic Forces group
<https://amolf.nl/research-groups/photonic-forces>`_ at `AMOLF <https://amolf.nl>`_, Amsterdam. It computes:

- optical and mechanical modes of cavities and unit cells (Bloch bands), and their coupling g0;
- stressed films released, with the modes and dissipation dilution of the released structure; thin films as plates;
- driven responses, waveguide ports and transmission;
- heat, photothermal forces and thermo-optic shifts;
- piezoelectricity: actuators, resonators, waves and transducers.

The :doc:`tutorial <tutorial>` is the manual: one notebook per skill, each a few minutes on an office computer.
:doc:`Explaining FEM <equations>` describes what the code solves and how: the finite-element method, and each
equation that is solved with it, for optics, mechanics and heat. :doc:`Validation <validation>` shows how
the results are checked, against exact answers, papers, earlier models and measurements, and where each check stands.
The :doc:`reference <api/index>` describes every module, function and class.

.. toctree::
   :maxdepth: 2
   :hidden:

   tutorial
   equations
   validation
   Reference <api/index>
