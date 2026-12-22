"""Experimental parts of phofo_sim: code that works on the structures it was tried on, but is not validated to the
standard of the rest (VALIDATION.md), and may change or go. Nothing here runs unless you call it: no
builder, mesh or solve of the package uses it.

detect.py
    Thin features found from the CAD faces of a structure (webs, slots, the slab against its mirror plane), to add
    to its declared features before meshing: ``detect.add_features(structure, "smoke")``.
phonon_conductivity.py
    The thermal conductivity of a silicon beam or film summed over phonons, each with its own boundary scattering:
    ``phonon_conductivity.conductivity(30, casimir_length=0.304)``, 1-600 K, fitted to the bulk curve from 3 K.
    Not used by `materials.Silicon`.
phonon_conductivity_benchmark.py
    It and the gray term of `materials.silicon_conductivity` against measured films and a wire: ``run()``; the
    measured points are in benchmarks/references.toml, ``[phonon_conductivity]``.
"""
