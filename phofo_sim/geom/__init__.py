"""Geometry builders: they turn a design into a Structure (phofo_sim/model).

.. For readers of the code; the site lists these itself.

    primitives
        Outlines, shapes as data, slabs, the canonical names of outside faces, periodic identification, the probe lines
        of a box PML.
    nanobeam
        Nanobeams with elliptical holes: unit cell, cavity, zipper and tethered zipper.
    ring
        A ring beside an absorbing ring, as a wedge of 180°/m (Primo 2020 Fig. 2; draft).
    sliced_nanobeam
        Nanobeams cut in two along their length, symmetric or with teeth cut from one strand (draft).
    split_beam
        Nanobeams cut across at their centre, one half moving and one held, the halves apart along z (Primo 2020;
        draft).
    corrugated_nanobeam
        Nanobeams with round holes and a corrugation beside each (Martínez's group, Ortiz 2024): unit cell and cavity
        (draft).
    snowflake
        Snowflake crystals and C-hole cavities, and devices with different sides: unit cells, waveguide cells, cavities.
    disk
        Free microdisks in air (Balram 2014).
    slab
        Your own planar slab: an outline and holes drawn in 2D (``primitives.rectangle``, ``ellipse``, ``polygon``),
        made into a model with its air, PML, mirror planes and features.
    layered
        A layered Bloch cell for piezoelectric waves: substrate, film, fingers, vacuum above and below (a surface or
        plate wave, an IDT's cell). Like chain, it takes Material objects, which a run's recipe cannot hold: no
        recipe, not in the registry, not imported here (``from phofo_sim.geom import layered``).
    chain
        Blocks on tethers: the cell of a phononic shield or a strut-and-block beam, a row of them clamped at its ends,
        a stack of layers (Si under a metal or LiNbO3), sloped walls; and the outline alone for a builder of its own.
        No recipe (see layered).

A design that has no builder of its own starts with slab.

.. For readers of the code; the site lists these itself.

    The larger builders keep their parts in files of their own; every public name is offered by the builder's module
    (``nanobeam.published``, ``snowflake.CHole``, ...):

    nanobeam_designs
        The designs as data: the Chan taper, hole lists, Chan 2012, fabrication design files (JSON).
    snowflake_designs
        The designs as data: the crystal, C-holes and their taper, Safavi-Naeini 2014 and 2010, Ren 2020, Kersul 2023,
        Chen 2026.
    snowflake_features
        The features of the snowflake models that the mesh must resolve.
    slab_features
        The features of a drawn slab, found from the drawing.
    surroundings
        The air and PML around a device, shared by the builders: a beam's box or cylinder, a planar device's box.
    registry
        The builders and design types a run's recipe can name (``@registry.builder``, ``@registry.design``), and the
        structure a recipe makes again (ps.load).
"""

from __future__ import annotations

from . import (
    angled_nanobeam,
    corrugated_nanobeam,
    disk,
    nanobeam,
    primitives,
    ring,
    slab,
    sliced_nanobeam,
    snowflake,
    split_beam,
)

__all__ = [
    "angled_nanobeam",
    "corrugated_nanobeam",
    "disk",
    "nanobeam",
    "primitives",
    "ring",
    "slab",
    "sliced_nanobeam",
    "snowflake",
    "split_beam",
]
