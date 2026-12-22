"""Write the reference pages of the site: one per module, under the name the module is used by.

A module is named as a user reaches it: ``phofo_sim.bloch``, not ``phofo_sim.solve.eigen.bloch``, the file it
lives in; a function or class likewise by the shortest name that offers it (``phofo_sim.Model``,
``phofo_sim.optics.solve``). The search starts at ``phofo_sim`` and goes one level deeper at a time, so the
shortest name is found first and everything is documented once.

A module offers:

- the names in its ``__all__``, when it has one;
- otherwise the public functions and classes it defines, and for a package those its ``__init__`` imports from
  its own files, and the modules below it.

Some files are reached by no such name: a package keeps them out of its ``__all__`` (geom/nanobeam_designs.py),
or offers a function of the same name in their place (``mechanics.release`` is the function, not release.py). They
get a page all the same, under the name of the file (``phofo_sim.physics.mechanics.release``), below the package
they are in, with whatever they define that no other page has. In the sidebar they go by their file name
(``release.py``). So every module has a page, and so has every public function and class: one that its module
leaves out of ``__all__`` is listed on the page of that module.

A page also names what its module offers but another page describes (model/structure.py defines
``phofo_sim.Structure``), under "Also here", so that a reader who opens the file finds the class. And the page of
a class starts with a table of its methods and properties (``class_members``, used by
_templates/autosummary/class.rst). The page of a function or class that another file defines than the one of the
page it is listed on starts with a link to the page of that file (_templates/autosummary/defined_in.rst): the
equations are in the docstring of physics/optics/forms.py, and ``optics.forms`` is listed on the page of optics.

The sidebar of the reference is GROUPS below: the modules of ``phofo_sim`` under a few headings, in the order of
a simulation. On the Reference page each heading has a few lines on what it groups, with links to the pages that
matter most, and the table of its modules. A module that is in no group comes under "More".

``write(folder)`` is called from conf.py. The pages it writes are not kept in git.

Windows does not tell ``Release`` from ``release`` in a file name, so where a module offers a class and a function
whose names differ only in capitals, the page of the class gets ``-class`` in its file name
(``autosummary_filename_map`` in conf.py).
"""

import functools
import importlib
import inspect
import pkgutil
import sys
from collections import deque
from pathlib import Path

ROOT = "phofo_sim"

GROUPS = [  # (heading in the sidebar, what the Reference page says below it, the modules of phofo_sim under it)
    (
        "A structure",
        """What is simulated, before any equation is solved. A geometry builder
(:mod:`geom.nanobeam <phofo_sim.geom.nanobeam>`, :mod:`geom.slab <phofo_sim.geom.slab>`,
:mod:`geom.snowflake <phofo_sim.geom.snowflake>`) turns a design into a :class:`~phofo_sim.Structure`: the shape, a
:class:`~phofo_sim.materials.Material` for each region, the mirror planes and the lattice, and the critical
dimensions that a mesh must resolve (:mod:`features <phofo_sim.features>`).
:meth:`Structure.mesh <phofo_sim.Structure.mesh>` meshes it into a :class:`~phofo_sim.Model`, the input of every
solver. Its targets are a :class:`~phofo_sim.MeshSettings`, and :func:`~phofo_sim.convergence` records whether the
mesh is fine enough.""",
        ["materials", "geom", "model", "features", "symmetry", "mesh"],
    ),
    (
        "Equations and solves",
        """What is computed on a Model. :func:`optics.solve <phofo_sim.optics.solve>` and
:func:`mechanics.solve <phofo_sim.mechanics.solve>` give the eigenmodes of a cavity,
:func:`bloch.solve <phofo_sim.bloch.solve>` the bands of a unit cell, and
:func:`optomechanics.g0 <phofo_sim.optomechanics.g0>` the coupling of every pair of an optical and a mechanical
mode. :func:`mechanics.release <phofo_sim.mechanics.release>` relaxes the film stress of a released structure,
:func:`thermal.heat <phofo_sim.thermal.heat>` gives the temperature rise of absorbed light, and
:func:`driven.solve <phofo_sim.driven.solve>` the response to a source at given frequencies, which
:mod:`modal <phofo_sim.modal>` takes apart into modes and resonances. :mod:`design <phofo_sim.design>` turns
it around: a 2D structure on pixels (:class:`~phofo_sim.design.PixelModel`), optimized with
:class:`~phofo_sim.design.MMA` for a functional of one of its modes, with the derivatives from an adjoint and the
fabrication rules as constraints. The equations themselves, in the order of a simulation, are on the page
:doc:`Explaining FEM </equations>`.""",
        ["optics", "mechanics", "optomechanics", "thermal", "bloch", "driven", "modal", "design"],
    ),
    (
        "Results",
        """What a solve gives back, and what to do with it. The results show themselves as tables and plots:
:class:`~phofo_sim.results.ModeSet` for eigenmodes, :class:`~phofo_sim.results.Bands` for bands and
:class:`~phofo_sim.results.CouplingTable` for g0. :mod:`plotting <phofo_sim.plotting>` draws cuts through meshes
and fields, and :mod:`view3d <phofo_sim.view3d>` shows them in 3D. :func:`~phofo_sim.save` and
:func:`~phofo_sim.load` keep results in run folders (:mod:`runs <phofo_sim.runs>`), and :func:`~phofo_sim.sweep`
repeats a computation over parameter values, into a :class:`~phofo_sim.SweepStudy`.""",
        ["results", "plotting", "view3d", "runs", "sweep"],
    ),
    (
        "Benchmarks and experiments",
        """How the code is checked, and what is not checked yet. Each module of
:mod:`benchmarks <phofo_sim.benchmarks>` is a case with a known answer, from a paper or from theory
(:mod:`chan2012 <phofo_sim.benchmarks.chan2012>`, :mod:`mie_sphere <phofo_sim.benchmarks.mie_sphere>`,
:mod:`stressed_beam <phofo_sim.benchmarks.stressed_beam>`), which any change to the code can be run against.
:mod:`experimental <phofo_sim.experimental>` holds code that works on the structures it was tried on, but is not
validated to the standard of the rest. What the benchmarks and the larger runs found is on the page
:doc:`Validation </validation>`.""",
        ["benchmarks", "experimental"],
    ),
    (
        "Used by all",
        """What the other modules stand on; a simulation seldom calls these itself.
:mod:`linalg <phofo_sim.linalg>` has the direct factorization and the eigensolver,
:mod:`units <phofo_sim.units>` the units, the constants and the conversions between frequencies and eigenvalues,
and :mod:`typehints <phofo_sim.typehints>` the types that many signatures share.
:mod:`environment <phofo_sim.environment>` is behind :func:`~phofo_sim.limit_threads`,
:func:`~phofo_sim.limit_memory` and :func:`~phofo_sim.check_environment`, and
:mod:`messages <phofo_sim.messages>` behind every :class:`~phofo_sim.SimulationWarning` and status line.""",
        ["linalg", "units", "environment", "messages", "typehints"],
    ),
    (
        "The folders",
        """The folders of the code whose parts are used by a shorter name, for a reader who comes from the files.
:mod:`physics <phofo_sim.physics>` holds :mod:`optics <phofo_sim.optics>`,
:mod:`mechanics <phofo_sim.mechanics>`, :mod:`optomechanics <phofo_sim.optomechanics>` and
:mod:`thermal <phofo_sim.thermal>`; :mod:`solve <phofo_sim.solve>` holds :mod:`bloch <phofo_sim.bloch>`,
:mod:`driven <phofo_sim.driven>` and :mod:`modal <phofo_sim.modal>`; and :mod:`io <phofo_sim.io>` holds
:mod:`runs <phofo_sim.runs>`, behind :func:`~phofo_sim.save` and :func:`~phofo_sim.load`. Their pages have what
is described nowhere else, such as :class:`~phofo_sim.physics.EigenProblem`.""",
        ["physics", "solve", "io"],
    ),
]

INDEX = """Reference
=========

Every module, function and class of the package, written from the docstrings.

The names used most are at the top of the package: :doc:`phofo_sim <phofo_sim>` has :class:`~phofo_sim.Model`,
:class:`~phofo_sim.Structure`, :func:`~phofo_sim.save`, :func:`~phofo_sim.load`, :func:`~phofo_sim.sweep` and the
settings of the computer (:func:`~phofo_sim.limit_threads`, :func:`~phofo_sim.limit_memory`). The modules below are
grouped as a simulation goes: what a structure is, the equations and the ways to solve them, what comes out, and
what all of them use.

.. toctree::
   :hidden:

   phofo_sim <phofo_sim>
{groups}"""

GROUP = """
{heading}
{underline}

{text}

.. toctree::
   :hidden:
   :titlesonly:
   :caption: {heading}

{entries}

.. currentmodule:: {root}

.. autosummary::

{names}
"""

PAGE = """{title}
{underline}

.. automodule:: {name}
{options}{modules}{members}"""

MODULES = """
.. toctree::
   :hidden:
   :titlesonly:

{entries}
"""

TABLE = """
.. autosummary::

{names}
"""

HIDDEN = """
The files behind the functions of the same name, with what they say about the whole:

.. list-table::
   :widths: 20 80
   :class: autosummary longtable

{rows}
"""

ELSEWHERE = """
.. rubric:: Also here

Each of these is described once, under the shortest name that reaches it:

.. autosummary::

{names}
"""

MEMBERS = """
.. rubric:: {heading}

.. currentmodule:: {name}

.. autosummary::
   :toctree: generated

{names}
"""


def offered(module):
    """(name, value) of what a module offers: functions, classes and modules of phofo_sim.

    A second name of a function or class (``Film = Plate``, an old name kept for scripts) is left out: it is described
    under its own name.
    """
    package = hasattr(module, "__path__")
    listed = getattr(module, "__all__", None)
    for name, value in list(vars(module).items()):
        if name.startswith("_") or (listed is not None and name not in listed):
            continue
        home = value.__name__ if inspect.ismodule(value) else getattr(value, "__module__", None)
        if not isinstance(home, str) or not (home == ROOT or home.startswith(ROOT + ".")):
            continue
        below = package and home.startswith(module.__name__ + ".")
        if inspect.ismodule(value):
            if listed is not None or below:
                yield name, value
        elif inspect.isclass(value) or inspect.isfunction(value):
            if value.__name__ == name and (listed is not None or below or home == module.__name__):
                yield name, value


def discover():
    """The pages: {name of a module: {"module", "modules" (the pages below it), "functions", "classes", ...}}.

    First the modules that a name reaches, by the shortest name; then the files that none reaches, by their own.
    "elsewhere" has the full names of what the module offers or defines and another page describes. "homes" has,
    for a function or class that another file defines than the one of this page, the page of that file.
    """
    import phofo_sim

    files = [info.name for info in pkgutil.walk_packages(phofo_sim.__path__, ROOT + ".")]
    for name in files:
        importlib.import_module(name)  # also the modules that `import phofo_sim` leaves out (benchmarks)

    pages, seen, page_of = {}, {id(phofo_sim)}, {id(phofo_sim): ROOT}  # page_of: where each thing is described

    def add(name, module, members):
        modules, functions, classes = [], [], []
        for member, value in members:
            if id(value) in seen:
                continue
            seen.add(id(value))
            if inspect.ismodule(value):
                modules.append(f"{name}.{member}")
                page_of[id(value)] = f"{name}.{member}"
                queue.append((f"{name}.{member}", value))
            else:
                page_of[id(value)] = f"{name}.{member}"
                (classes if inspect.isclass(value) else functions).append(member)
        pages[name] = {"module": module, "modules": modules, "functions": functions, "classes": classes, "file": False}

    queue = deque([(ROOT, phofo_sim)])
    while queue:
        name, module = queue.popleft()
        add(name, module, offered(module))

    for name in sorted(files):  # a package comes before the files in it
        module = sys.modules[name]
        if id(module) in seen:
            continue
        seen.add(id(module))
        page_of[id(module)] = name
        parent = page_of[id(sys.modules[name.rpartition(".")[0]])]
        pages[parent]["modules"].append(name)
        add(name, module, [])
        pages[name]["file"] = True

    for name, page in pages.items():  # what a module defines and no page has yet: left out of an __all__, or in a file
        module = page["module"]
        for member, value in vars(module).items():
            defined = (inspect.isclass(value) or inspect.isfunction(value)) and value.__module__ == module.__name__
            if defined and not member.startswith("_") and id(value) not in seen:
                seen.add(id(value))
                page_of[id(value)] = f"{name}.{member}"
                page["classes" if inspect.isclass(value) else "functions"].append(member)

    for name, page in pages.items():
        module = page["module"]
        defined = [v for v in vars(module).values() if getattr(v, "__module__", None) == module.__name__]
        described = [page_of.get(id(value)) for _, value in offered(module)] + [page_of.get(id(v)) for v in defined]
        here = {name, *page["modules"]}
        page["elsewhere"] = [
            full
            for full in dict.fromkeys(described)  # each once, in the order of the module
            if full and full not in here and full.rpartition(".")[0] != name
        ]
        homes = {
            m: page_of.get(id(sys.modules[getattr(module, m).__module__])) for m in page["functions"] + page["classes"]
        }
        page["homes"] = {member: home for member, home in homes.items() if home and home != name}
    return pages


def indented(lines):
    return "\n".join(f"   {line}" for line in lines)


def is_hidden(module):
    """Whether a module cannot be reached as an attribute of its package: a function there has its name."""
    package, _, name = module.__name__.rpartition(".")
    return getattr(sys.modules[package], name, None) is not module


def summary(module):
    """The first sentence of the docstring of a module."""
    first = " ".join((inspect.getdoc(module) or "").split("\n\n")[0].split())
    sentence = first.split(". ")[0].rstrip(":.")
    return f"{sentence}." if sentence else ""


def class_members(cls):
    """The methods and the properties that a class defines and describes, each in the order of the code."""
    methods, properties = [], []
    for member, value in vars(cls).items():
        if member.startswith("_") or not getattr(value, "__doc__", None):
            continue
        if isinstance(value, (property, functools.cached_property)):
            properties.append(member)
        elif inspect.isfunction(value) or isinstance(value, (classmethod, staticmethod)):
            methods.append(member)
    return {"methods": methods, "properties": properties}


def write(folder):
    """Write the pages into a folder, and make each module importable by the name it is used by.

    Returns the pages (see `discover`), {full name: file name} for the classes whose page needs another file
    name than their own, {full name: `class_members`} for every class, and {full name: (page, `summary`)} of the
    file that defines a function or class, where that is not the page it is listed on.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    pages = discover()
    objects = {f"{name}.{member}" for name, page in pages.items() for member in page["functions"] + page["classes"]}
    texts, file_names, members, defined_in = {}, {}, {}, {}

    def short(name):
        """What a page goes by in the sidebar, below its package: the last part of its name, or its file name."""
        last = name.rpartition(".")[2]
        if not pages[name]["file"]:
            return last
        return f"{last}/" if hasattr(pages[name]["module"], "__path__") else f"{last}.py"

    def rows(parent, names):
        """The modules as rows of a table on the page of their package: by the name that finds them from there."""
        names = [name for name in names if not is_hidden(pages[name]["module"])]
        return indented(name[len(parent) + 1 :] if name.startswith(parent + ".") else name for name in names)

    def hidden(names):
        """A table of the files that the table of modules cannot hold: it would show the function of the same name."""
        names = [name for name in names if is_hidden(pages[name]["module"])]
        if not names:
            return ""
        rows = [f"* - :doc:`{short(name)} </api/{name}>`\n  - {summary(pages[name]['module'])}" for name in names]
        return HIDDEN.format(rows=indented("\n".join(rows).split("\n")))

    for name, page in pages.items():
        sys.modules.setdefault(name, page["module"])  # autodoc imports what it documents by name
        modules = [] if name == ROOT else page["modules"]  # those of phofo_sim itself are on the first page
        texts[f"{name}.rst"] = PAGE.format(
            title=name,
            underline="=" * len(name),
            name=name,
            # a file with the name of a function that is documented (sweep.py, ps.sweep): no second target
            options="   :no-index:\n" if name in objects else "",
            modules=(
                MODULES.format(entries=indented(f"{short(m)} <{m}>" for m in modules))
                + "\n.. rubric:: Modules\n"
                + (TABLE.format(names=rows(name, modules)) if rows(name, modules) else "")  # all may be hidden
                + hidden(modules)
                if modules
                else ""
            ),
            members="".join(
                MEMBERS.format(heading=heading, name=name, names=indented(names))
                # a class page is laid out by _templates/autosummary/class.rst, which lists its methods
                for heading, names in [("Functions", page["functions"]), ("Classes", page["classes"])]
                if names
            )
            + (ELSEWHERE.format(names=indented(page["elsewhere"])) if page["elsewhere"] else ""),
        )
        members.update({f"{name}.{c}": class_members(getattr(page["module"], c)) for c in page["classes"]})
        defined_in.update({f"{name}.{m}": (home, summary(pages[home]["module"])) for m, home in page["homes"].items()})
        lower = {function.lower() for function in page["functions"]}
        file_names.update({f"{name}.{c}": f"{name}.{c}-class" for c in page["classes"] if c.lower() in lower})

    top = pages[ROOT]["modules"]
    grouped = [
        (heading, text, [f"{ROOT}.{m}" for m in names if f"{ROOT}.{m}" in top]) for heading, text, names in GROUPS
    ]
    rest = [name for name in top if not any(name in names for _, _, names in grouped)]
    texts["index.rst"] = INDEX.format(
        groups="".join(
            GROUP.format(
                heading=heading,
                underline="-" * len(heading),
                text=text,
                root=ROOT,
                entries=indented(f"{short(name)} <{name}>" for name in names),
                names=rows(ROOT, names) + "\n" + hidden(names),
            )
            for heading, text, names in [*grouped, ("More", "The modules that are in no group yet.", rest)]
            if names
        )
    )

    for file_name, text in texts.items():
        page = folder / file_name
        if not page.exists() or page.read_text(encoding="utf-8") != text:
            page.write_text(text, encoding="utf-8")
    for page in folder.glob("*.rst"):
        if page.name not in texts:
            page.unlink()  # the page of a module that is gone
    return pages, file_names, members, defined_in
