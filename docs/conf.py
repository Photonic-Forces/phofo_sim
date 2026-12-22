"""Sphinx configuration of the phofo_sim documentation: the tutorial (the example notebooks) and the reference.

Build, from the root of the repository, with the packages of the "docs" extra (pip install -e ".[docs]"):

    python -m sphinx -b html docs docs/_build/html

and open docs/_build/html/index.html. The site is published from main by .github/workflows/docs.yml.

The tutorial is the notebooks of examples/, with their output. The build first runs the notebooks that changed
since their last run (run_notebooks.py), each in its own folder in examples/, and keeps the copies with output in
docs/tutorial/. The first build runs them all: about as long as running them by hand. To build without running
any, for work on the reference:

    PHOFO_SIM_DOCS_NOTEBOOKS=off python -m sphinx -b html docs docs/_build/html

The reference is written from the docstrings: reference.py lists what every module offers, and check_docstrings.py
checks the docstrings without building.
"""

import os
import shutil
import sys
from pathlib import Path

from sphinx import addnodes

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reference  # noqa: E402
import run_notebooks  # noqa: E402

import phofo_sim  # noqa: E402
import validation  # noqa: E402

project = "phofo_sim"
author = "Photonic Forces group"
# The version is shown on every page but kept out of their HTML, so that a new version changes one file of the kept
# site and not all 800 pages: _static/version.js, the same in every version, loads _static/release.js, which
# `write_release` writes into the built site from phofo_sim.__version__. Sphinx's own release stays empty, since it
# would go into documentation_options.js, whose checksum every page carries in its link.
release = ""
RELEASE = phofo_sim.__version__

extensions = [
    "sphinx.ext.autodoc",  # reads the docstrings
    "sphinx.ext.autosummary",  # the tables of functions, and a page for each
    "numpydoc",  # lays out NumPy-style docstrings
    "myst_nb",  # notebooks and Markdown files as pages
]
templates_path = ["_templates"]
exclude_patterns = ["_build", "validation/summary"]  # the tables validation.rst shows are no pages

# ---------------------------------------------------------------------------------------------- the reference
# One page per module, under the name it is used by (phofo_sim.bloch); see reference.py.
_, autosummary_filename_map, class_members, defined_in = reference.write(HERE / "api")
# for the table of methods on the page of a class, and the link to the file that defines a function or class
autosummary_context = {"class_members": class_members, "defined_in": defined_in}

autosummary_generate = True  # write the page of each function and class in an autosummary table
default_role = "autolink"  # `name` links to the page of name when there is one, and is code otherwise
autodoc_typehints = "none"  # the docstring gives the types; the signature stays as short as the call
numpydoc_show_class_members = False  # the class page lists the methods itself (_templates/autosummary/class.rst)


def short_names(app, doctree):
    """In the sidebar, a function or class goes by its own name: its module is the entry above it."""
    for node in doctree.findall(addnodes.toctree):
        node["entries"] = [
            (
                title or page.rpartition(".")[2].removesuffix("-class") if page.startswith("api/generated/") else title,
                page,
            )
            for title, page in node["entries"]
        ]


def write_release(app, exception):
    """Write _static/release.js into the built site: it puts phofo_sim's version beside its name in the header."""
    if exception is not None or app.builder.format != "html":
        return
    show = f'el.textContent = "{project} {RELEASE}";'
    (Path(app.outdir) / "_static" / "release.js").write_text(
        "// Written by docs/conf.py from phofo_sim.__version__.\n"
        "(function () {\n"
        f'  const show = () => document.querySelectorAll(".logo__title").forEach((el) => {{ {show} }});\n'
        '  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", show);\n'
        "  else show();\n"
        "})();\n",
        encoding="utf-8",
    )


def setup(app):
    app.connect("doctree-read", short_names, priority=400)  # before Sphinx itself reads the tables of contents
    app.connect("build-finished", write_release)


# ----------------------------------------------------------------------------------------------- the tutorial
# Sphinx only reads files below docs/, so the pages come from docs/tutorial/ (not kept in git): the copy of each
# notebook that run_notebooks.py made, with its output, and the Markdown pages of examples/.
EXAMPLES, TUTORIAL = run_notebooks.EXAMPLES, run_notebooks.TUTORIAL

NOTEBOOKS = os.environ.get("PHOFO_SIM_DOCS_NOTEBOOKS", "run")  # "run", "off", or "allow-failures"
if NOTEBOOKS != "off":
    failed = run_notebooks.run()  # only the notebooks that changed since their last run
    if failed and NOTEBOOKS != "allow-failures":  # a page would show a notebook that stopped half-way
        raise RuntimeError(
            f"{failed} example notebook(s) failed (above): the site would show them stopped at the error. Fix them, "
            "or build anyway with PHOFO_SIM_DOCS_NOTEBOOKS=allow-failures (and do not commit those pages)."
        )
for relative in [*run_notebooks.notebooks(), *(page.relative_to(EXAMPLES) for page in EXAMPLES.glob("*.md"))]:
    source, target = EXAMPLES / relative, TUTORIAL / relative
    notebook = relative.suffix == ".ipynb"  # one that has not run yet is shown as it is in examples/
    if not target.exists() or (not notebook and target.read_bytes() != source.read_bytes()):
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)

# ---------------------------------------------------------------------------------------------- the validation
# The record and the benchmark data as pages, and the tables of the record's summary; see validation.py.
validation.write(HERE / "validation")

nb_execution_mode = "off"  # the pages show the output the copies hold; Sphinx itself runs nothing
nb_merge_streams = True  # the progress lines of a solve as one block
myst_heading_anchors = 4  # links to the sections of a Markdown page
suppress_warnings = [
    "myst.xref_missing",  # a notebook's link to a source file, which is no page of the site
    "myst.header",  # a notebook whose headings skip a level
]

# -------------------------------------------------------------------------------------------------- the look
html_theme = "pydata_sphinx_theme"
html_title = project  # the version beside it comes from _static/release.js (see `release` above)
html_static_path = ["_static"]
html_js_files = ["version.js"]
# collapse_navigation: the left sidebar lists only the branch of the current page. Uncollapsed, each of the ~700
# reference pages carried the whole reference in its sidebar, 120 kB a page, and the kept site was 105 MB, not 37.
html_theme_options = {
    "show_prev_next": False,
    "navigation_with_keys": False,
    "show_toc_level": 2,
    "collapse_navigation": True,
}
html_sidebars = {"equations": []}  # one page, with nothing below it: no sidebar on the left
html_copy_source = False  # no copy of each page's source beside it
