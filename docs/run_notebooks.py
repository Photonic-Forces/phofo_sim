"""Run the example notebooks and keep a copy of each, with its output, in docs/tutorial/ for the site.

    python docs/run_notebooks.py                  # the notebooks that changed since their last run
    python docs/run_notebooks.py 12_stress        # those whose path holds one of the words, changed or not
    python docs/run_notebooks.py --drop-old       # run nothing: delete the copies of notebooks that changed since

A notebook runs in its own folder in examples/, exactly as when it is run by hand: it finds its data files and
the scripts it imports, and writes its run folders there. The notebook in examples/ is not touched; the copy with
the output goes to docs/tutorial/, which is not kept in git. The copy remembers the cells it was run from, so a
notebook is run again only when its cells changed. In the copy, a status line that was redrawn while a step ran
shows once, with its last text, and folders and the computer are not named (``tidy``).

conf.py calls ``run()`` at the start of a build, unless PHOFO_SIM_DOCS_NOTEBOOKS is "off". A notebook that fails
is kept with the output up to the failing cell and its error, and is run again by the next build; the build stops
there, unless PHOFO_SIM_DOCS_NOTEBOOKS is "allow-failures".
"""

import hashlib
import json
import os
import platform
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parent / "examples"
TUTORIAL = HERE / "tutorial"
SKIP = {"runs", ".ipynb_checkpoints", "__pycache__", "data"}
KEY = "phofo_sim_docs"  # where a copy keeps the fingerprint of the cells it was run from
TIMEOUT = 3600  # seconds for one cell


def notebooks():
    """The example notebooks, as paths relative to examples/."""
    found = []
    for path in sorted(EXAMPLES.rglob("*.ipynb")):
        relative = path.relative_to(EXAMPLES)
        if not SKIP & set(relative.parts) and not any(part.endswith("_runs") for part in relative.parts):
            found.append(relative)
    return found


def fingerprint(notebook):
    """A hash of the cells of a notebook: their kind and text, not their output."""
    cells = [(cell["cell_type"], "".join(cell["source"])) for cell in notebook["cells"]]
    return hashlib.sha256(json.dumps(cells).encode("utf-8")).hexdigest()


def is_current(relative):
    """Whether docs/tutorial/ holds a finished run of this notebook as it is now."""
    target = TUTORIAL / relative
    if not target.exists():
        return False
    source = json.loads((EXAMPLES / relative).read_text(encoding="utf-8"))
    kept = json.loads(target.read_text(encoding="utf-8"))
    return kept.get("metadata", {}).get(KEY) == fingerprint(source) and not live_views(kept)


def drop_old():
    """Delete the copies that are not a finished run of a notebook as it is now. Returns how many current ones stay."""
    current = {TUTORIAL / relative for relative in notebooks() if is_current(relative)}
    for path in sorted(TUTORIAL.rglob("*.ipynb")):
        if path not in current:
            print(f"no output shown for {path.relative_to(TUTORIAL).as_posix()}: it changed since its last run")
            path.unlink()
    return len(current)


def as_shown(text):
    """Printed text as a terminal or Jupyter leaves it: after a carriage return, what follows overwrites the line."""
    lines = []
    for line in text.split("\n"):
        shown = ""
        for part in line.split("\r"):
            shown = part + shown[len(part) :]
        lines.append(shown.rstrip())  # a status line is padded with spaces to cover the one before it
    return "\n".join(lines)


def without_names(text):
    """Text without what names the computer it was made on: this checkout's folder, the home folder, the computer.

    A warning says where its code is, and a saved run which computer made it. On the page the path starts in this
    checkout (phofo_sim\\linalg\\eigen.py), the home folder is ~ and the computer is called "computer".
    """
    root, home = str(HERE.parent), str(Path.home())
    shown = [(root + os.sep, "")]
    if root.startswith(home + os.sep):  # as IPython writes it in a traceback
        shown.append(("~" + root[len(home) :] + os.sep, ""))
    shown += [(root, "."), (home, "~")]
    for path, short in shown:
        for form in (path.replace("\\", "\\\\"), path, path.replace("\\", "/")):  # in a repr, as it is, as a URL
            text = re.sub(re.escape(form), lambda _: short, text, flags=re.IGNORECASE)
    host = platform.node()
    return re.sub(re.escape(host), "computer", text, flags=re.IGNORECASE) if len(host) > 3 else text


def tidy(notebook):
    """Join the printed pieces of each cell, and keep of a status line only its last text.

    A status line (``phofo_sim.messages.Status``) is redrawn every second, and a run keeps every redraw as an
    output of its own: on a page they would all show, one below the other.
    """
    for cell in notebook["cells"]:
        outputs = []
        for output in cell.get("outputs", []):
            if output["output_type"] != "stream":
                outputs.append(output)
                continue
            output["text"] = "".join(output["text"])
            last = outputs[-1] if outputs else None
            if last is not None and last["output_type"] == "stream" and last["name"] == output["name"]:
                last["text"] += output["text"]
            else:
                outputs.append(output)
        for output in outputs:
            if output["output_type"] == "stream":
                output["text"] = without_names(as_shown(output["text"]))
            for kind, value in output.get("data", {}).items():
                if kind.startswith("text/"):
                    output["data"][kind] = without_names("".join(value))
            if "traceback" in output:
                output["traceback"] = [without_names(line) for line in output["traceback"]]
                output["evalue"] = without_names(output["evalue"])
        if cell["cell_type"] == "code":
            cell["outputs"] = [o for o in outputs if o["output_type"] != "stream" or o["text"].strip()]


def prepare_kernel_environment():
    """Set what the kernels inherit: this checkout of phofo_sim first on the path, and 3D views as pictures.

    A 3D view (PyVista) is by default a widget that talks to a server in the kernel, and a page of the site has no
    kernel: there it shows "unable to connect". As a picture it shows on the page. The backend is set whatever it
    was before, so that a shell or session with the live viewer switched on still makes pages that work.
    """
    package_root = str(HERE.parent)
    paths = [p for p in os.environ.get("PYTHONPATH", "").split(os.pathsep) if p]
    if package_root not in paths:
        os.environ["PYTHONPATH"] = os.pathsep.join([package_root, *paths])
    os.environ["PYVISTA_JUPYTER_BACKEND"] = "static"


def live_views(notebook):
    """The execution counts of the cells whose output holds a widget, which needs a running kernel to show."""
    return [
        cell.get("execution_count")
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
        and any("application/vnd.jupyter.widget-view+json" in o.get("data", {}) for o in cell.get("outputs", []))
    ]


def run_one(relative):
    """Run one notebook in its folder and write the copy with its output. Returns the error, or None."""
    import nbclient
    import nbformat

    prepare_kernel_environment()
    source = EXAMPLES / relative
    notebook = nbformat.read(source, as_version=4)
    mark = fingerprint(json.loads(source.read_text(encoding="utf-8")))
    for cell in notebook.cells:
        if cell.cell_type == "code":
            cell.outputs, cell.execution_count = [], None
    client = nbclient.NotebookClient(
        notebook, timeout=TIMEOUT, kernel_name="python3", resources={"metadata": {"path": str(source.parent)}}
    )
    error = None
    try:
        client.execute()
        live = live_views(notebook)
        if live:
            raise RuntimeError(
                f"cells {live} show a live 3D view, which needs a running kernel: on the page it cannot connect"
            )
        notebook.metadata[KEY] = mark
    except Exception as failure:  # the copy keeps the output up to the failing cell, and is run again next time
        error = failure
        notebook.metadata.pop(KEY, None)
    tidy(notebook)
    target = TUTORIAL / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    nbformat.write(notebook, target)
    return error


def run(words=()):
    """Run the notebooks that changed, or those whose path holds one of the words. Returns how many failed."""
    todo = [n for n in notebooks() if (any(word in n.as_posix() for word in words) if words else not is_current(n))]
    failed = 0
    for number, relative in enumerate(todo, start=1):
        print(f"running notebook {number}/{len(todo)}: {relative.as_posix()} ...", flush=True)
        started = time.perf_counter()
        error = run_one(relative)
        seconds = time.perf_counter() - started
        if error is None:
            print(f"  done in {seconds:.0f} s", flush=True)
        else:
            failed += 1
            last = str(error).strip().splitlines()[-1] if str(error).strip() else type(error).__name__
            print(f"  FAILED after {seconds:.0f} s: {last}", flush=True)
    return failed


if __name__ == "__main__":
    if sys.argv[1:] == ["--drop-old"]:
        print(f"{drop_old()} of {len(notebooks())} notebooks have the output of their present cells")
        sys.exit()
    sys.exit(1 if run(sys.argv[1:]) else 0)
