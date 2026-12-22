"""Check the docstrings of phofo_sim: the NumPy format, and text that Sphinx can lay out.

    python docs/check_docstrings.py                         # the whole package
    python docs/check_docstrings.py phofo_sim/solve         # some folders or files

Run it from the root of the repository, with the packages of the "docs" extra. It prints one line per problem and exits with 1 when
there is one. Checked are every module, and every public function, class, method and property (a name without a
leading underscore, in a class without one):

- numpydoc's own checks, those of CHECKS below: a docstring is there, its summary is one line, every parameter is
  described, in the order of the signature and with a type, a returned value is described, the sections are known
  ones in the usual order;
- that docutils reads the text without a warning: what Sphinx would print as a warning when it builds the site;
- that no indented text stands where a code sample was meant: such text needs ``::`` before it, or ``>>>``.

On Windows, set PYTHONUTF8=1: the docstrings hold Γ, µ and ².
"""

import ast
import importlib
import inspect
import io
import sys
import warnings
from pathlib import Path

from docutils import nodes
from docutils.core import publish_doctree
from numpydoc.docscrape import NumpyDocString
from numpydoc.docscrape_sphinx import get_doc_object
from numpydoc.validate import validate

PACKAGE = Path(__file__).resolve().parents[1] / "phofo_sim"

CHECKS = {
    *("GL03", "GL05", "GL06", "GL07", "GL08", "GL10"),  # blank lines, tabs, sections, a docstring at all
    *("SS01", "SS02", "SS03", "SS04", "SS06"),  # the summary: there, capital, period, no indent, one line
    *("PR01", "PR02", "PR03", "PR04", "PR05", "PR06", "PR07", "PR08", "PR09", "PR10"),  # the parameters
    *("RT01", "RT02", "RT03", "RT04", "RT05", "YD01"),  # what is returned or yielded
}
SPHINX_ONLY = ("Unknown interpreted text role", "Unknown directive type", "No role entry", "No directive entry")
FREE_TEXT = ("Extended Summary", "Notes", "Examples", "Warnings")  # the sections that are plain reST


def public_names(tree):
    """The dotted names, within a module, of its public functions and classes and of their public members."""

    def walk(body, prefix):
        for node in body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.name[0] != "_":
                yield prefix + node.name, node.lineno
                if isinstance(node, ast.ClassDef):
                    yield from walk(node.body, prefix + node.name + ".")

    return list(walk(tree.body, ""))


def rest_problems(text, block_quotes):
    """What docutils says about a text, as a list of messages; with block_quotes, indented text is one too."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # report_level 2: docutils drops the messages of its later passes (an undefined |substitution|) below it
        settings = {
            "report_level": 2,
            "halt_level": 5,
            "warning_stream": io.StringIO(),
            "file_insertion_enabled": False,
        }
        tree = publish_doctree(text, settings_overrides=settings)
    found = []
    for message in tree.findall(nodes.system_message):
        text_of = message.astext().replace("\n", " ")
        if message["level"] >= 2 and not any(known in text_of for known in SPHINX_ONLY):
            found.append(f"reST: {text_of[:200]}")
    if block_quotes and any(True for _ in tree.findall(nodes.block_quote)):
        found.append("reST: indented text that is no code block; end the line before it with ::, or use >>> lines")
    return found


def check_object(module, name):
    """The problems of one function, class, method or property."""
    full = f"{module.__name__}.{name}"
    try:
        result = validate(full)
    except Exception as error:  # an object that cannot be reached by its name, e.g. one defined under a condition
        return [f"could not be loaded: {error!r}"]
    found = [f"{code} {message}" for code, message in result["errors"] if code in CHECKS]
    obj = module
    for part in name.split("."):
        obj = inspect.getattr_static(obj, part) if inspect.isclass(obj) else getattr(obj, part)
    if isinstance(obj, (staticmethod, classmethod)):
        obj = obj.__func__
    if inspect.isclass(obj) and issubclass(obj, BaseException) and "__init__" not in vars(obj):
        found = [line for line in found if not line.startswith("PR01")]  # an exception takes its message
    docstring = inspect.getdoc(obj)
    if not docstring:
        return found
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found += rest_problems(str(get_doc_object(obj, config={"show_class_members": False})), block_quotes=False)
        parsed = NumpyDocString(docstring)
    for section in FREE_TEXT:
        lines = parsed[section]
        if lines:
            found += [f"{section}: {m}" for m in rest_problems("\n".join(lines), block_quotes=True) if "indented" in m]
    return list(dict.fromkeys(found))


def check_file(path):
    """The problems of one file, as (line number, name, message)."""
    relative = path.resolve().relative_to(PACKAGE.parent).with_suffix("")
    parts = relative.parts[:-1] if relative.name == "__init__" else relative.parts
    tree = ast.parse(path.read_text(encoding="utf-8"))
    try:
        module = importlib.import_module(".".join(parts))
    except Exception as error:
        return [(1, "(module)", f"could not be imported: {error!r}")]
    found = []
    docstring = ast.get_docstring(tree)
    if not docstring:
        found.append((1, "(module)", "GL08 The module does not have a docstring"))
    else:
        found += [(1, "(module)", message) for message in rest_problems(docstring, block_quotes=True)]
    for name, line in public_names(tree):
        found += [(line, name, message) for message in check_object(module, name)]
    return found


def main(arguments):
    targets = [Path(argument) for argument in arguments] or [PACKAGE]
    files = sorted(file for target in targets for file in ([target] if target.is_file() else target.rglob("*.py")))
    count = 0
    for file in files:
        for line, name, message in check_file(file):
            count += 1
            print(f"{file.as_posix()}:{line}: {name}: {message}")
    print(f"{count} problem(s) in {len(files)} file(s)")
    return 1 if count else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
