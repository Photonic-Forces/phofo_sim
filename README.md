<!--
The links are absolute because PyPI shows this file too, where relative ones break.
-->

![phofo_sim: a drum mode, light in a silicon disk, a gold nanosphere heated by a laser, and the optical and mechanical modes of a nanobeam](https://raw.githubusercontent.com/Photonic-Forces/phofo_sim/main/docs/figures/social_preview.png)

# phofo_sim: 3D finite-element simulations of nanophotonic, nanomechanical and optomechanical devices

[![Documentation](https://github.com/Photonic-Forces/phofo_sim/actions/workflows/docs.yml/badge.svg?branch=main)](https://photonic-forces.github.io/phofo_sim/)
[![CI](https://github.com/Photonic-Forces/phofo_sim/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/Photonic-Forces/phofo_sim/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/phofo_sim)](https://pypi.org/project/phofo_sim/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25807312.svg)](https://doi.org/10.5281/zenodo.25807312)

phofo_sim is an open-source Python package for simulating nanophotonic, nanomechanical and optomechanical devices. It
solves the 3D equations by the finite-element method, using the [NGSolve](https://ngsolve.org) finite-element library and
its mesher [Netgen](https://github.com/NGSolve/netgen). It was originally developed in the
[Photonic Forces group](https://amolf.nl/research-groups/photonic-forces) at [AMOLF](https://amolf.nl), Amsterdam.

## Key features

* Optical eigenmodes with perfectly matched layers, for radiation loss and quality factors. Mechanical eigenmodes of
  anisotropic solids, such as cubic silicon in any orientation.
* Bloch bands of periodic cells on any lattice. Modes split into symmetry classes by mirror planes, also on planes
  that do not follow the axes.
* Optomechanical coupling g0 with its moving-boundary and photoelastic parts. Dissipative coupling (a complex g0)
  from quasinormal modes, and the complex mode volume.
* Prestressed structures: film and thermal stress relaxed on the released structure, the modes under that stress and
  their dissipation dilution. Thin films (trampolines, membranes) as plates, released with geometric nonlinearity.
* Driven responses to dipoles and plane waves, waveguide ports and transmission, absorption and extinction cross
  sections. Poles and residues of a driven response by projection on eigenmodes or by AAA rational fits.
* Metals and other materials whose permittivity follows the frequency, in modes and in driven responses: plasmons with
  their loss split into what leaves and what each region absorbs.
* Heat: steady and harmonic responses, thermal modes, reduced models for responses in time, time stepping, interfaces
  with a thermal boundary conductance, radiating faces and material constants that follow the temperature. From
  these: photothermal forces, their dynamical backaction, thermo-optic shifts and bistability.
* Piezoelectricity: actuators, resonators, waves and interdigital transducers, and piezo-optomechanical transducers
  with their couplings, efficiency and added noise.
* Geometry builders for nanobeam cavities, zippers, sliced, split, corrugated and angle-etched nanobeams, snowflake
  crystals and C-hole cavities, disks and rings. Your own designs drawn as a 2D slab, read from a GDS layout, or
  built with Netgen's OCC geometry.
* Meshes that report how many elements each critical dimension of the geometry gets, presets calibrated against the
  benchmarks, convergence studies and parameter sweeps.
* Fast sparse direct solvers: MKL PARDISO on x86 processors, Apple Accelerate on Apple Silicon and, when asked for,
  cuDSS on an NVIDIA GPU. The memory a factorization needs is predicted before it starts, and runs are saved in
  folders that are checked when loaded.

## Getting started

```bash
pip install phofo_sim
```

or from a clone of this repository:

```bash
pip install -e .
```

The exact versions the tests passed with are in [requirements.txt](https://github.com/Photonic-Forces/phofo_sim/blob/main/requirements.txt). With conda,
`conda env create -f environment.yml` makes an environment named `phofo_sim` with everything installed. Then check
the installation:

```python
import phofo_sim as ps
ps.check_environment()      # versions, and whether the fast solver is active
```

System requirements:

* Python 3.11 or later (tested on 3.13)
* Windows or Linux on an x86-64 processor, where pip installs MKL; or a Mac with Apple Silicon and macOS
  15.5 or later, with Apple's command line tools (`xcode-select --install`) to compile a small C file on first use
* Memory to match the model: the examples run in minutes on a desktop computer, while a 3D cavity at full
  resolution can need tens of GB

Optional extras: `pip install "phofo_sim[gds]"` to read GDS layouts, `[view3d]` for 3D views (PyVista), `[docs]`
to build the documentation and `[test]` to run the tests.

A first example, the bands of a nanobeam mirror cell (Chan et al. 2012):

```python
import phofo_sim as ps
from phofo_sim import bloch
from phofo_sim.geom import nanobeam

ps.limit_threads(4)
ps.limit_memory()                                       # refuse a solve that needs more than half the memory
design = nanobeam.published("Chan2012")                 # lengths in µm
model = nanobeam.unit_cell(design, "mirror").mesh("medium")   # prints the mesh report
bands = bloch.solve(model, k=bloch.path("Γ", "X", n=20), physics="optics",
                    symmetry={"y": "pec", "z": "pmc"}, window=(120e12, 260e12))
bands.plot()
bands.gap_at("X", around=194e12)                        # (173.7e12, 206.3e12): the paper has 174-207 THz
```

## Documentation

https://photonic-forces.github.io/phofo_sim/

The documentation holds the tutorial, the equations that are solved and how, the validation record and the
reference of every module, function and class.

To build a local copy, install the `docs` extra and run Sphinx from the root of this repository:

```bash
pip install -e ".[docs]"
```

```bash
python -m sphinx -b html docs docs/_build/html
```

The build runs the example notebooks so that the pages show their output; set `PHOFO_SIM_DOCS_NOTEBOOKS=off` to
build without running them. Open `docs/_build/html/index.html` in a browser.

## Examples

The notebooks in [examples/](https://github.com/Photonic-Forces/phofo_sim/tree/main/examples) are the manual. The numbered ones teach one skill each, in a few minutes on a
desktop computer:

1. Bands of the nanobeam mirror cell
2. Nanobeam cavity: optical and mechanical modes and g0
3. Your own slab: a design drawn in 2D
4. Is the mesh good enough?
5. Your own shape with netgen.occ
6. Changing a design: sweeps
7. From fabrication, and back
8. Running on a simulation computer
9. Driving a structure: sources, ports and transmission
10. Gratings and metasurfaces: plane waves on periodic cells
11. Dissipative coupling: how the motion changes the optical loss
12. Stress: released strings, films and trampolines
13. Heat: photothermal forces, thermo-optic shifts and bistability
14. Heat in time: pulses, trains, radiation, and constants that follow the temperature
15. Gold nanoparticles: from light to heat, on a substrate, in time
16. Plasmons: metals whose ε follows the frequency, where their light goes, and a metasurface
17. Piezoelectricity: actuators, resonators, waves and IDTs
18. A piezo-optomechanical transducer: couplings, efficiency and added noise

[examples/devices/](https://github.com/Photonic-Forces/phofo_sim/tree/main/examples/devices) goes further into single devices: a zipper cavity, a sliced nanobeam and
snowflake C-hole cavities. [Concepts](https://github.com/Photonic-Forces/phofo_sim/blob/main/examples/concepts.md) explains the terms the notebooks use.

## Validation

Every solver is checked against exact solutions (Mie resonances, elastic waves in a box, heat conduction with known
solutions) and against results published in more than 40 papers. [VALIDATION.md](https://github.com/Photonic-Forces/phofo_sim/blob/main/VALIDATION.md) lists every
comparison and what is still open, and leads to the sections on each, with what limits its accuracy. Where each reference value comes from is in
[BENCHMARK_DATA.md](https://github.com/Photonic-Forces/phofo_sim/blob/main/phofo_sim/benchmarks/BENCHMARK_DATA.md), and the values with their tolerances are in
[references.toml](https://github.com/Photonic-Forces/phofo_sim/blob/main/phofo_sim/benchmarks/references.toml).

The default test suite runs most benchmarks on coarse meshes in about a minute:

```bash
python -m pytest
```

`python -m pytest -m slow` runs the slower ones, which take about 25 minutes.

Reference values are taken from the cited scientific literature, from published verification examples of other software
(Ansys, Abaqus and MathWorks) and from earlier simulations of the group; each benchmark says which. The constants of
the package's materials come from the literature and from data sheets, each with its source. A benchmark that
reproduces a published simulation takes the geometry and the constants of that simulation, and says so. phofo_sim's
own results are calculated independently, using NGSolve. This project is not affiliated with the makers of other
simulation software.

Some values were read from open data sets; [BENCHMARK_DATA.md](https://github.com/Photonic-Forces/phofo_sim/blob/main/phofo_sim/benchmarks/BENCHMARK_DATA.md#data-repositories)
lists them with their DOIs and licences.

## Changelog

[CHANGELOG.md](https://github.com/Photonic-Forces/phofo_sim/blob/main/CHANGELOG.md) lists every change that alters computed results. `ps.load` warns when a saved run is
older than such a change.

## Contributing

phofo_sim is research software, shared as it is, without support. You are welcome to contribute by forking this
repository and sending pull requests, or by reporting bugs on the issues page. How to set up a development
environment and run the tests is in [CONTRIBUTING.md](https://github.com/Photonic-Forces/phofo_sim/blob/main/CONTRIBUTING.md).

## Citing

If you use phofo_sim in published work, please cite the version you used: [CITATION.cff](https://github.com/Photonic-Forces/phofo_sim/blob/main/CITATION.cff) has the
details, and each release has its own DOI on Zenodo. Please also cite NGSolve and Netgen, which do the
finite-element work underneath:

* J. Schöberl, *C++11 Implementation of Finite Elements in NGSolve*, ASC Report 30/2014, TU Wien (2014)
* J. Schöberl, *NETGEN: An advancing front 2D/3D-mesh generator based on abstract rules*, Computing and
  Visualization in Science 1, 41-52 (1997)

## License

This project is licensed under the [Apache License 2.0](https://github.com/Photonic-Forces/phofo_sim/blob/main/LICENSE); see also [NOTICE](https://github.com/Photonic-Forces/phofo_sim/blob/main/NOTICE).

phofo_sim installs its dependencies as separate packages and bundles none of them. NGSolve and Netgen are licensed
under the LGPL-2.1; the licences of the other dependencies are listed with each package. On x86 processors, pip also
installs Intel MKL. It is free to use but proprietary, under the Intel Simplified Software License.

## Acknowledgements

This code was initially developed by Menno Jansen under supervision of Ewold Verhagen at AMOLF. This work is part of
the research programme of the Dutch Research Council (NWO). It is supported by an NWO Vrij Programma (680-92-18-04)
grant. It is also funded by the European Union (EquSpace, Grant Agreement No. 101185817 and Q-MEME, Grant Agreement No.
101088055). Views and opinions expressed are however those of the authors only and do not necessarily reflect those of
the European Union or the European Research Council Executive Agency. Neither the European Union nor the granting
authority can be held responsible for them.
