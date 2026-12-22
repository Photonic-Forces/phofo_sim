"""The output file of a validation run: what the script prints, kept in a results folder next to it.

From a script in a topic's folder (validation/<topic>/)::

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # validation/, from a script in a topic's folder
    from run_output import start_output

    start_output("film", __file__)                                 # 4 threads; from here on print() goes to both
    start_output("chan2009_coupling", __file__, args.threads, args.memory_gb)

The file is results/<study>_<label>_<computer>_<date>.txt (UTF-8, whatever the console is). The label is the
command line's arguments, without those that only steer the run (--threads, --memory-gb, --check-only, which ends
the name in _check instead): ``run_example.py --level full --stiffen --threads 16`` on a computer named
workstation writes example_level-full_stiffen_workstation_20261202_2011.txt; a run with no arguments has no label. A value follows its
option's name directly when it is a number and after a - otherwise; a list is joined by commas, and a list of more
than six as first..last. --tag only adds its value (for what is not an argument, such as which commit ran).

The file starts with the computer, its threads and memory, the commit of the code (when it is a git checkout) and
the script's arguments, so that a file copied from another computer says what made it. Warnings and the traceback of an error go into
it as well; progress messages that the console overwrites do not.

``append_row(path.with_suffix(".csv"), row)`` keeps a table beside it, one row per case as it ends. This module
puts the phofo_sim of its own checkout (the repository root, ..) ahead of the installed one, so import it before
phofo_sim.

A run that a later one with the same name (but the date) replaces goes to results/old/ by hand, when nothing cites
it. ``python run_output.py --index`` writes each results folder's INDEX.md: one line per file with the computer, the
date, the commit, the arguments and whether it finished.
"""

import argparse
import atexit
import csv
import datetime
import platform
import re
import shlex
import subprocess
import sys
from pathlib import Path

# The package of the checkout this file is in (phofo_sim/ next to validation/), ahead of the installed one: a copy
# of the repository then runs its own phofo_sim without changing the installed one. The output's second line says
# which code ran.
_PACKAGE = Path(__file__).resolve().parents[1]
if (_PACKAGE / "phofo_sim" / "__init__.py").exists():
    sys.path.insert(0, str(_PACKAGE))

import phofo_sim as ps  # noqa: E402
from phofo_sim.environment import memory_limit_gb, total_memory_gb  # noqa: E402


class Tee:
    """Writes to several streams at once: the console and the output file.

    Parameters
    ----------
    *streams : file-like
        The streams to write to, each with ``write`` and ``flush``.
    """

    def __init__(self, *streams):
        self.streams = streams

    def write(self, text):
        """Write text to every stream and flush each.

        Parameters
        ----------
        text : str
            The text to write.

        Returns
        -------
        int
            The number of characters written: the length of `text`.
        """
        for stream in self.streams:
            stream.write(text)
            stream.flush()
        return len(text)

    def flush(self):
        """Flush every stream."""
        for stream in self.streams:
            stream.flush()


class FinalLines:
    """A file that keeps what the console ends up showing.

    Of a line that progress messages overwrite with \\r, only its last text is kept. A line that is not finished
    when the program ends is written then (atexit).

    Parameters
    ----------
    file : file-like
        The open text file to write the lines to.
    """

    def __init__(self, file):
        self.file, self.pending = file, ""
        atexit.register(self.close)

    def write(self, text):
        """Write the finished lines of the text, each as the last text it shows after any \\r.

        Parameters
        ----------
        text : str
            The text to write; what follows its last newline waits for the next write.

        Returns
        -------
        int
            The number of characters taken: the length of `text`.
        """
        *lines, self.pending = (self.pending + text).split("\n")
        for line in lines:
            shown = [part for part in line.split("\r") if part.strip()]
            self.file.write((shown[-1].rstrip() if shown else "") + "\n")
        return len(text)

    def flush(self):
        """Flush the file."""
        self.file.flush()

    def close(self):
        """Write a line that is not finished yet, and flush the file."""
        if self.pending.strip() and not self.file.closed:
            self.write("\n")
        self.file.flush()


def git_version(code):
    """The branch and commit of a git checkout, with "+changes" if it has uncommitted edits.

    Parameters
    ----------
    code : str or pathlib.Path
        A folder in the checkout.

    Returns
    -------
    str
        "<branch> <short commit>[+changes]", or "unknown (git not found)" when git cannot be run.
    """

    def git(*args):
        return subprocess.run(["git", *args], cwd=code, capture_output=True, text=True).stdout.strip()

    try:
        changed = "+changes" if git("status", "--porcelain", "--untracked-files=no") else ""
        return f"{git('rev-parse', '--abbrev-ref', 'HEAD')} {git('rev-parse', '--short', 'HEAD')}{changed}"
    except OSError:
        return "unknown (git not found)"


RUN_CONTROL = {"threads", "memory-gb", "check-only"}  # steer the run, not what it computes: not in the name
COMPUTER = re.compile(r"_(?P<computer>[A-Za-z0-9-]+)_(?P<stamp>\d{8}_\d{4})(?P<kind>_[a-z]+)?$")
# The line of a script that caught the error of one of its runs and went on: "FAILED after 1993 s: MemoryError: ...".
# Not "<benchmark> (full): FAILED", a benchmark that ran and missed its reference.
CAUGHT = re.compile(r"^\s*FAILED(?: after \S+ s)?: \S", re.MULTILINE)


def label(arguments):
    """The part of an output's name that says what ran.

    Parameters
    ----------
    arguments : list of str or str
        The command line's arguments, as sys.argv[1:], or as one string.

    Returns
    -------
    str
        The arguments without those of RUN_CONTROL, as option name and value(s) joined by _; "" for none. Cut at 90
        characters.
    """
    if isinstance(arguments, str):
        arguments = shlex.split(arguments, posix=False)
    groups, name = [], None
    for token in arguments:
        if token.startswith("--"):
            name = token[2:]
            groups.append([name])
        elif not groups or token.startswith("-") and not re.fullmatch(r"-[\d.]+(e-?\d+)?", token):
            groups.append(["", token])  # a positional argument
        else:
            groups[-1].append(token)
    parts = []
    for name, *values in groups:
        if name in RUN_CONTROL:
            continue
        allowed = r"[^A-Za-z0-9.+=_-]+" if name == "tag" else r"[^A-Za-z0-9.+=-]+"
        values = [re.sub(allowed, "-", value.strip("\"'")).rstrip("-") or "-" for value in values]
        joined = ",".join(values) if len(values) <= 6 else f"{values[0]}..{values[-1]}"
        if name == "tag" or not name:
            parts.append(joined)
        elif not values:
            parts.append(name)
        else:
            parts.append(name + ("" if re.match(r"[-+.\d]", joined) else "-") + joined)
    text = "_".join(parts)
    return text if len(text) <= 90 else text[:90].rstrip("_,.-")


def output_path(study, script, check_only=False, kind="", arguments=None, stamp=None, computer=None):
    """The path of an output file, results/<study>_<label>_<computer>_<date>[_check|_<kind>].txt next to a script.

    The results folder is made if needed.

    Parameters
    ----------
    study : str
        The first part of the file's name.
    script : str or pathlib.Path
        The running script (``__file__``); the results folder is next to it.
    check_only : bool, default False
        End the name in _check (a run that only prints sizes).
    kind : str, default ""
        End the name in _<kind> instead, when not `check_only` and not empty.
    arguments : list of str or str, optional
        The arguments the label is made of (`label`); default sys.argv[1:].
    stamp : str, optional
        The date, as YYYYMMDD_HHMM; default now.
    computer : str, optional
        The computer's name, lower case in the name; default this computer's (platform.node()).

    Returns
    -------
    path : pathlib.Path
        The output file's path.
    stamp : str
        The date in its name, as YYYYMMDD_HHMM.
    """
    stamp = stamp or f"{datetime.datetime.now():%Y%m%d_%H%M}"
    folder = Path(script).resolve().parent / "results"
    folder.mkdir(exist_ok=True)
    name = "_".join(part for part in (study, label(sys.argv[1:] if arguments is None else arguments)) if part)
    computer = (computer or platform.node().split(".")[0]).lower()
    ending = "_check" if check_only else f"_{kind}" if kind else ""
    return folder / f"{name}_{computer}_{stamp}{ending}.txt", stamp


def start_output(study, script, threads=4, memory_gb=None, check_only=False, computer=None):
    """Print from here on to the console and to an output file as well.

    The file is results/<study>_<label>_<computer>_<date>.txt next to `script` (`output_path`). It starts with the
    computer, the code and the arguments. Standard error goes to it too.

    Parameters
    ----------
    study : str
        The first part of the file's name.
    script : str or pathlib.Path
        The running script (``__file__``); the results folder is next to it.
    threads : int, default 4
        For ps.limit_threads.
    memory_gb : float, optional
        The factorization limit, in GB (ps.limit_memory). None: the limit already set, half the memory when the
        script imported the tests' conftest.
    check_only : bool, default False
        The file's name ends in _check (a run that only prints sizes).
    computer : str, optional
        The computer's name in the file's name and its first line; default this computer's (platform.node()).

    Returns
    -------
    pathlib.Path
        The output file's path.
    """
    ps.limit_threads(threads)
    if memory_gb:
        ps.limit_memory(memory_gb)
    path, stamp = output_path(study, script, check_only, computer=computer)
    file = FinalLines(open(path, "w", encoding="utf-8"))
    sys.__stdout__.reconfigure(errors="replace")  # a console that cannot show π or µ shows ? instead of stopping
    sys.stdout, sys.stderr = Tee(sys.__stdout__, file), Tee(sys.__stderr__, file)
    limit = f"limit {memory_limit_gb():.0f} GB" if memory_limit_gb() else "no limit"
    print(
        f"{study}, {computer or platform.node()}, {threads} threads, {total_memory_gb() or float('nan'):.0f} GB, "
        f"{limit}, {stamp}"
    )
    code = Path(ps.__file__).resolve().parents[1]
    print(
        f"code: {code} ({git_version(code)}), phofo_sim {ps.__version__}; arguments: {' '.join(sys.argv[1:]) or 'none'}"
    )
    return path


def print_memory(model, physics, classes, near, label=None, k=None, order=None):
    """Print the unknowns of one solve and the memory its factorization will need, for a run with --check-only.

    The numbers come from ps.predict_memory.

    Parameters
    ----------
    model : Model
        The meshed structure.
    physics : {"optics", "mechanics"}
        The physics of the solve.
    classes : dict of str to str
        The symmetry class, e.g. ``{"y": "symmetric", "z": "symmetric"}``.
    near : float
        The frequency the solve looks around, in Hz.
    label : str, optional
        The line's name; default the physics.
    k : str, optional
        For a periodic cell, the wavevector ("X", ...), which it needs.
    order : int, optional
        The element order of the solve, when it is not the package's default.
    """
    unknowns, predicted, held = ps.predict_memory(model, physics, classes, near=near, k=k, order=order)
    print(f"  {label or physics}: {unknowns} unknowns, factorization {predicted:.1f} GB (+ {held:.1f} GB held)")


def append_row(path, row):
    """Append one row to a .csv, its header first when the file is new: a table that grows as the cases end.

    Parameters
    ----------
    path : pathlib.Path
        The .csv (``start_output(...).with_suffix(".csv")``).
    row : dict
        The row, by column name; every row of one file needs the same columns.
    """
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row))
        if new:
            writer.writeheader()
        writer.writerow(row)


def header(path):
    """What the first lines of an output file say: computer, date, commit, arguments.

    Parameters
    ----------
    path : pathlib.Path
        The output file, UTF-8 or UTF-16 (PowerShell 5's Tee-Object).

    Returns
    -------
    dict of str to str
        "computer", "date" (YYYY-MM-DD HH:MM) and "commit", "" where the file does not say; "arguments",
        "(not recorded)" where it does not say; "status": "error" (a traceback, or a "FAILED: ..." or
        "FAILED after ... s: ..." line of a script that caught the error of one of its runs and went on),
        "tests failed" (pytest's summary) or "finished".
    """
    data = path.read_bytes()
    utf16 = data[:2] in (b"\xff\xfe", b"\xfe\xff")  # PowerShell 5's Tee-Object
    text = data.decode("utf-16" if utf16 else "utf-8", errors="replace")
    found = COMPUTER.search(path.stem)
    head = "\n".join(text.splitlines()[:6])
    commit = re.search(r"\((?:[\w./-]+ )?([0-9a-f]{7}(?:\+changes)?)\)", head)
    arguments = re.search(r"arguments: (.*)", head)
    if "Traceback (most recent call last)" in text or CAUGHT.search(text):
        status = "error"
    elif re.search(r"=+ .*\d+ failed", text):  # pytest's summary line
        status = "tests failed"
    else:
        status = "finished"
    return {
        "computer": found["computer"] if found else "",
        "date": f"{found['stamp'][:4]}-{found['stamp'][4:6]}-{found['stamp'][6:8]} {found['stamp'][9:11]}:{found['stamp'][11:]}"
        if found
        else "",
        "commit": commit[1] if commit else "",
        "arguments": arguments[1].strip() if arguments else "(not recorded)",
        "status": status,
    }


def newest_first(path):
    """Sort key: by the name without computer and date, then the newest first.

    Parameters
    ----------
    path : pathlib.Path
        An output file.

    Returns
    -------
    tuple of (str, int)
        The name without computer and date, and minus the date as a number (0 for a name without one).
    """
    found = COMPUTER.search(path.stem)
    return (COMPUTER.sub("", path.stem), -int(found["stamp"].replace("_", "")) if found else 0)


def write_index(folder):
    """Write INDEX.md of a results folder: a table of its .txt files (old/ below), newest first per study.

    Parameters
    ----------
    folder : pathlib.Path
        The results folder.

    Returns
    -------
    pathlib.Path
        The INDEX.md written.
    """
    lines = [
        f"# {folder.parent.name}: results",
        "",
        "Written by `python validation/run_output.py --index`; do not edit. A .csv of the same name",
        "holds the table of the .txt. `old/` holds runs that a later one replaced and nothing cites.",
        "",
    ]
    for sub, title in ((folder, None), (folder / "old", "## old")):
        files = sorted(sub.glob("*.txt"), key=newest_first)
        if not files:
            continue
        if title:
            lines += [title, ""]
        lines += ["| file | computer | date | commit | arguments | status |", "|---|---|---|---|---|---|"]
        for file in files:
            info = header(file)
            csv = " (+ .csv)" if file.with_suffix(".csv").exists() else ""
            link = f"{'old/' if title else ''}{file.name}"
            lines.append(
                f"| [{file.name}]({link}){csv} | {info['computer']} | {info['date']} | {info['commit']} | "
                f"`{info['arguments'] or 'none'}` | {info['status']} |"
            )
        lines.append("")
    (folder / "INDEX.md").write_text("\n".join(lines), encoding="utf-8")
    return folder / "INDEX.md"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Write INDEX.md in every results folder under the given folders.")
    parser.add_argument("--index", nargs="*", metavar="FOLDER", help="default: this folder (validation/)")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    for root in [Path(f) for f in args.index] if args.index else [here]:
        for folder in sorted(root.rglob("results")):
            if folder.is_dir():
                print(write_index(folder))
