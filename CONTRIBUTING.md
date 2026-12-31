# Contributing to phofo_sim

phofo_sim is research software, shared as it is, without support. Contributions are welcome all the same: bug
reports, fixes, new geometries, materials and benchmarks. A pull request may take a while to be looked at.

## Reporting a bug

Open an issue with:

* what you ran: the smallest script that shows the problem, ideally at the `"smoke"` mesh level;
* what you expected, and what happened instead (the full error message, or the numbers);
* the output of `ps.check_environment()`, which gives the versions and the solver in use.

## Setting up

Fork the repository and clone your fork. Use a Python environment of its own (Python 3.11 or later; the tests
run on 3.13), on a local disk. With conda, from the root of the repository:

```bash
conda env create -f environment.yml
```

```bash
conda activate phofo_sim
```

Without conda, in a fresh venv:

```bash
pip install -r requirements.txt
```

```bash
pip install -e .
```

`requirements.txt` holds the exact versions the tests passed with, including the tools below.

Notebooks are committed without their outputs, through a git filter. Set it up once in every clone, with the
environment active, from the root of the repository:

```bash
nbstripout --install --attributes .gitattributes
```

## Before a pull request

**Format and check the code.** The settings are in `pyproject.toml` (120-character lines):

```bash
ruff format .
```

```bash
ruff check .
```

**Run the tests.**

```bash
python -m pytest
```

The default run takes about a minute on four cores. `python -m pytest -m slow` adds the slower cases (about 25
minutes); run it after a change to the solvers, the forms or the meshing. `tests/geometry/` meshes every geometry
builder and checks that the mesh report finds each feature the builder declares: run it after changing a builder
(`python -m pytest tests/geometry`). `tests/manual/` holds checks that take minutes, and the notebook run; pytest
runs them only when named.

**Keep the default run fast.** A new feature comes with a test that runs in seconds on a small model. Checks that
take longer go under `tests/manual/` or are marked `@pytest.mark.slow`.

**Write docstrings and type hints.** Docstrings are in the
[NumPy format](https://numpydoc.readthedocs.io/en/latest/format.html), and every function has type hints;
`phofo_sim/solve/eigen/bloch.py` is a good example to copy. An equation is written in LaTeX under `.. math::`, in
a raw docstring. Check a docstring without building the site:

```bash
python docs/check_docstrings.py phofo_sim/solve/eigen/bloch.py
```

**Keep the units.** Lengths in µm, frequencies in Hz (not rad/s), material constants in SI units
(`phofo_sim/units.py`).

**Record changes to results.** A change that alters the numbers computed for the same input gets an entry in
[CHANGELOG.md](CHANGELOG.md) that starts with `- **changes results**`. `ps.load` recognises an entry by its first
100 characters and warns about runs saved before it, so the opening of an entry is not reworded afterwards.

**Validate new physics.** A new solver, form or benchmark is checked against an exact solution or a published
result, and the check is recorded:

* the reference values and their tolerances in `phofo_sim/benchmarks/references.toml`, with where each value was
  read;
* how the values were obtained (read off a figure, taken from a table, reconstructed) in
  `phofo_sim/benchmarks/BENCHMARK_DATA.md`;
* what was compared, the result and what limits its accuracy in the topic's file in
  [validation/record](validation/record/), with its row in the summary of [VALIDATION.md](VALIDATION.md); then
  `python docs/validation.py` writes the contents of VALIDATION.md again. The row's status is one of the words the
  summary defines (*pass*, *explained*, *open*, *not reproduced*) and nothing else; a remark goes in the column
  "agreement". `pytest tests/test_validation_record.py` checks this in a second.

**Build the documentation** after changing a docstring, a notebook or the validation record, if you can:

```bash
pip install -e ".[docs]"
```

```bash
python -m sphinx -b html docs docs/_build/html
```

The build runs the example notebooks that changed. Set `PHOFO_SIM_DOCS_NOTEBOOKS=off` to build without running
them. The checks of a pull request build the site like that, with `-W --keep-going`: a warning, such as a link that
leads nowhere, fails the check.

The site on GitHub does not run the notebooks. It takes their output from the branch `tutorial-output`, which holds
only the copies that a build leaves in `docs/tutorial/`; a notebook that changed since its last run shows its code
without output. After changing one, a maintainer runs it (`python docs/run_notebooks.py`), checks that the output
holds no names of folders or computers, and replaces that branch:

```bash
cd docs/tutorial
git init -b tutorial-output
git add .
git commit -m "Output of the example notebooks"
git push --force https://github.com/Photonic-Forces/phofo_sim.git tutorial-output
```

Afterwards, delete the folder `docs/tutorial/.git`.

## Pull requests

Every change to `main` goes through a pull request, which needs the checks to pass and the approval of a
maintainer. Keep a pull request to one coherent set of changes, and say in its description what it changes and how it
was checked.

## Licence

By contributing, you agree that your contribution is licensed under the Apache License 2.0, as the rest of the
project ([LICENSE](LICENSE), section 5).
