"""phofo_sim: 3D finite-element simulations of nanophotonic, nanomechanical and optomechanical devices, on NGSolve.

Conventions everywhere: lengths in µm, frequencies in Hz (see ``phofo_sim.units``).

The folders follow a simulation: what a structure is (materials, geom, model, mesh), the equations (physics), the
ways to solve them (solve), what comes out (results, plotting), and what all of them use (linalg, io). README.md
has a first example.

.. For readers of the code; the site lists these itself.

    ps.check_environment()      versions, and whether the fast solver path works
    ps.limit_threads(4)         keep an office computer usable while a model runs
    ps.limit_memory()           refuse a factorization that needs more than half the memory, before it starts
    ps.predict_memory(...)      the memory the factorization of a solve will need, without running it
    ps.units                    physical constants; frequency <-> eigenvalue conversions
    ps.materials                Silicon, GaAs, Isotropic, Vacuum, Air
    ps.geom                     nanobeam, sliced_nanobeam, snowflake, disk; slab: your own planar slab drawn in 2D
    ps.Structure, ps.Model      the contract between geometry and physics (phofo_sim/model)
    ps.plane, ps.symmetry       mirror planes in any direction, lattices, the symmetry group
    ps.features                 critical dimensions the mesh must resolve
    ps.check_structure          the builder contract tests, on any Structure (your own geometry too)
    ps.mesh, ps.convergence     mesh presets and the mesh report; refine a structure and record what converged
    ps.sweep, ps.load_sweep     parameter sweeps: build, mesh and measure a structure on a grid of values
    ps.optics, ps.mechanics     optical and mechanical modes of a Model (optics.solve, mechanics.solve);
                                optics.ModeVolume (the complex mode volume, the shift of a small particle);
                                mechanics.release (the stress of a film, relaxed), mechanics.film (thin films as plates)
    ps.optomechanics            g0 of pairs of modes; the photothermal force and the backaction
    ps.thermal                  heat: the temperature of absorbed light, the thermal modes, heat sources
    ps.piezo                    piezoelectricity: the potential of a mode and its frequency shift, electrodes,
                                capacitance, motional circuits and g to a resonator, the admittance; the coupled
                                solve is mechanics.solve(..., piezoelectric=...)
    ps.bloch                    Bloch bands of a periodic cell
    ps.driven                   the response to a source at given frequencies; driven.ports for waveguides
    ps.modal                    a driven response decomposed: onto eigenmodes (project), or by AAA (aaa)
    ps.results                  Bands, ModeSet, CouplingTable: tables and plots that carry the mesh status
    ps.plotting, ps.view3d      cuts through a mesh and through mode fields; 3D views (needs pyvista)
    ps.linalg                   eigensolver, direct solvers and their checks
    ps.save, ps.load, ps.runs   run folders: save results, reload them with the model rebuilt and checked
    phofo_sim.design            inverse design on pixels: filter, projection, 2D pixel model with adjoint
                                derivatives, connectivity and fabrication checks, MMA (import it by name)
    ps.benchmarks               analytic and published cases, each against its reference (benchmarks/__init__.py)
"""

from __future__ import annotations

__version__ = "0.4.1"

from . import materials, units
from .environment import MemoryLimitExceeded, check_environment, limit_memory, limit_threads
from .io import load, runs, save
from .mesh import Coarsening, MeshSettings, convergence
from .messages import InaccurateFactorizationWarning, SimulationWarning, UnstableStructureWarning
from .model import Film, Model, PMLSpec, Structure, StructureError, check_structure, features, plane, symmetry
from .physics import mechanics, optics, optomechanics, piezo, thermal
from .physics.problem import predict_memory
from .plotting import view3d
from .solve import driven, modal
from .solve.eigen import bloch
from .sweep import SweepStudy, load_sweep, sweep
