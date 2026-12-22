"""Writes the pages of the validation record for the site, from the files that hold it, and the record's contents.

The record is kept beside the code: VALIDATION.md (its contents, the summary, what is open), one file per topic in
validation/record/, and phofo_sim/benchmarks/BENCHMARK_DATA.md for where the reference values come from. Sphinx only
reads files below docs/, so `write` copies them to docs/validation/ (not kept in git), with their links to each other
turned into links between the pages.

It also writes what validation.rst shows of the record's summary, in docs/validation/summary/: one table per group
of benchmarks, and the number of comparisons of each status per group. So the numbers on that page are the
record's, and are not kept twice. A group of the record that validation.rst does not show stops the build. In these
tables and in the summary on the record's page the name of a paper is a link to the paper, taken from the index of
BENCHMARK_DATA.md.

After a section of the record is added, renamed or moved, ``python docs/validation.py`` writes the contents in
VALIDATION.md again from the headings of the topic files (tests/test_validation_record.py says when that is due).
"""

import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORD = HERE.parent / "VALIDATION.md"
TOPICS = HERE.parent / "validation" / "record"  # the sections of the record, a file per topic
DATA = HERE.parent / "phofo_sim" / "benchmarks" / "BENCHMARK_DATA.md"
PAGE = HERE / "validation.rst"

STATUSES = ["pass", "explained", "open", "not reproduced"]  # as the record's summary defines them


def slug(heading):
    """The file name of a group's table: its heading in lower case, with a hyphen for what is not a letter."""
    return re.sub(r"[^a-z0-9]+", "-", heading.lower()).strip("-")


def headings(text):
    """The headings of a Markdown file with the anchors GitHub and Forgejo give them.

    Parameters
    ----------
    text : str
        The file's text.

    Returns
    -------
    list of (int, str, str)
        The level (1 for ``#``), the heading and its anchor; a second heading of the same name has "-1" behind it.
    """
    found, times, code = [], {}, False
    for line in text.splitlines():
        code ^= line.startswith("```")
        heading = re.match(r"(#+) (.+)", line)
        if code or not heading:
            continue
        title = heading[2].strip()
        text_only = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", title)  # of a link its text, without the address
        anchor = re.sub(r"[^\w\- ]", "", text_only.lower()).replace(" ", "-")
        n = times[anchor] = times.get(anchor, -1) + 1
        found.append((len(heading[1]), title, f"{anchor}-{n}" if n else anchor))
    return found


def contents(record):
    """The contents of the record: a list of links to every section of the topic files.

    Parameters
    ----------
    record : str
        The text of VALIDATION.md. Its contents give the order of the topics; a new file goes to the end.

    Returns
    -------
    str
        The text between the two comments that mark the contents in VALIDATION.md.
    """
    files = sorted(path.name for path in TOPICS.glob("*.md"))
    now = re.findall(r"^- \[[^\]]+\]\(validation/record/([^)#]+)\)", record, flags=re.M)
    files.sort(key=lambda name: now.index(name) if name in now else len(now))
    lines = []
    for name in files:
        for level, title, anchor in headings((TOPICS / name).read_text(encoding="utf-8")):
            place = f"validation/record/{name}" + (f"#{anchor}" if level > 1 else "")
            lines.append("  " * (level - 1) + f"- [{title}]({place})")
    return "\n## Contents\n\n" + "\n".join(lines) + "\n"


def with_contents(record):
    """The text of VALIDATION.md with its contents written again."""
    before, rest = record.split("<!-- contents: start -->", 1)
    after = rest.split("<!-- contents: end -->", 1)[1]
    return f"{before}<!-- contents: start -->{contents(record)}<!-- contents: end -->{after}"


def cells(line):
    """The cells of one line of a Markdown table (a bar inside a cell is written as a backslash and a bar)."""
    return [cell.strip() for cell in re.split(r"(?<!\\)\|", line.strip()[1:-1])]


def summary(record):
    """The record's summary table by group.

    Parameters
    ----------
    record : str
        The text of VALIDATION.md.

    Returns
    -------
    dict of str to list of dict
        ``{group: rows}`` in the record's order, a row being ``{column: cell}`` with the columns of the table.
    """
    section = record.split("\n## Summary\n", 1)[1].split("\n## ", 1)[0]
    lines = [cells(line) for line in section.splitlines() if line.startswith("|")]
    columns, groups = lines[0], {}
    for line in lines[2:]:  # after the header and the line of dashes
        heading = re.fullmatch(r"\*\*(.+)\*\*", line[0])
        if heading and not any(line[1:]):
            groups[heading[1]] = []
            continue
        row = dict(zip(columns, line, strict=True))
        if row["status"] not in STATUSES:
            raise ValueError(f"VALIDATION.md, summary: {row['what']!r} has the status {row['status']!r}.")
        groups[list(groups)[-1]].append(row)
    return groups


def papers(data):
    """Where each paper of the benchmark data is online.

    Parameters
    ----------
    data : str
        The text of BENCHMARK_DATA.md.

    Returns
    -------
    dict of str to str
        ``{name: address}``, the name as the record writes it ("Chan 2012") and the address its doi or arXiv one,
        from the index's columns "Paper" and "Online".
    """
    section = data.split("\n## Index\n", 1)[1].split("\n## ", 1)[0]
    found = {}
    for line in section.splitlines():
        if not line.startswith("| ["):
            continue
        paper, _, online = cells(line)[:3]
        name = re.match(r"\[([^\]\d]+ \d{4})", paper)
        address = re.search(r"\]\((https://[^)]+)\)", online)
        if name and address:
            found[name[1]] = address[1]
    return found


def with_papers(cell, addresses):
    """A cell of the summary with the first mention of each paper as a link to it."""
    for name, address in addresses.items():
        cell = re.sub(rf"(?<!\[){re.escape(name)}\b", f"[{name}]({address})", cell, count=1)
    return cell


def site_links(text):
    """The links of a file of the record as they are between the pages of the site.

    docs/validation/ has record.md, benchmark_data.md and record/ with the topics. What is no page (a script, a
    folder, the changelog) becomes code.
    """
    text = re.sub(r"\]\((?:\.\./\.\./)?phofo_sim/benchmarks/BENCHMARK_DATA\.md", "](benchmark_data.md", text)
    text = re.sub(r"\]\((?:\.\./\.\./)?VALIDATION\.md", "](record.md", text)
    text = re.sub(r"\]\((?:\.\./\.\./)?validation/record/([^)]+)\)", r"](record/\1)", text)
    return re.sub(r"\[([^\]]+)\]\((?:(?:\.\./)+[^)]*|validation/(?:record/|README\.md))\)", r"`\1`", text)


def topic_page(topic):
    """A topic of the record as a page of the site, which is in the folder below the record's."""
    return re.sub(r"\]\((record|benchmark_data)\.md", r"](../\1.md", site_links(topic))


def record_page(record, addresses):
    """The front page of the record as a page of the site.

    In the first column of its summary the name of a paper is a link to the paper. The topics are its pages below it
    in the sidebar.
    """
    names = re.findall(r"^- \[[^\]]+\]\(validation/record/([^)#]+)\.md\)", record, flags=re.M)
    below = "\n```{toctree}\n:hidden:\n\n" + "".join(f"record/{name}\n" for name in names) + "```\n"
    record = site_links(record) + below
    before, heading, rest = record.partition("\n## Summary\n")
    section, mark, after = rest.partition("\n## ")
    lines = [
        re.sub(r"^\| ([^|]*)", lambda cell: "| " + with_papers(cell[1], addresses), line)
        for line in section.split("\n")
    ]
    return before + heading + "\n".join(lines) + mark + after


def table(header, rows):
    """A Markdown table as text."""
    lines = [header, ["---"] * len(header), *rows]
    return "".join("| " + " | ".join(line) + " |\n" for line in lines)


def group_table(rows, addresses):
    """The table of one group for validation.rst: without the mesh and the order.

    Its links into the record, validation/record/<topic>.md, are right on the site as they are.
    """
    shown = ["what", "against", "status", "agreement", "section"]
    body = [[row[column] for column in shown] for row in rows]
    body = [[with_papers(what, addresses), *rest] for what, *rest in body]
    return table([*shown[:-1], "in the record"], body)


def counts_table(groups):
    """How many comparisons of each group have each status, with the totals."""
    count = {
        group: [sum(row["status"] == status for row in rows) for status in STATUSES] for group, rows in groups.items()
    }
    total = [sum(column) for column in zip(*count.values(), strict=True)]
    body = [[group, *(str(n or "") for n in numbers), str(sum(numbers))] for group, numbers in count.items()]
    return table(["", *STATUSES, "all"], [*body, ["**all**", *(f"**{n}**" for n in [*total, sum(total)])]])


def put(path, text):
    """Write a file if its text changed, so that Sphinx reads again only what did."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists() or path.read_text(encoding="utf-8") != text:
        path.write_text(text, encoding="utf-8", newline="\n")


def write(folder):
    """Write the pages of the record and of the benchmark data, and the tables of the summary.

    Parameters
    ----------
    folder : pathlib.Path
        Where they go: docs/validation.

    Raises
    ------
    ValueError
        If the summary has a status it does not define, or a group whose table validation.rst does not show.
    """
    record = RECORD.read_text(encoding="utf-8")
    data = DATA.read_text(encoding="utf-8")
    groups = summary(record)
    page = PAGE.read_text(encoding="utf-8")
    missing = [group for group in groups if f"validation/summary/{slug(group)}.md" not in page]
    if missing:
        raise ValueError(f"validation.rst shows no table of the groups {missing} of VALIDATION.md's summary.")

    addresses = papers(data)
    put(folder / "record.md", record_page(record, addresses))
    topics = {path.name: path.read_text(encoding="utf-8") for path in TOPICS.glob("*.md")}
    for name, topic in topics.items():
        put(folder / "record" / name, topic_page(topic))
    for page in (folder / "record").glob("*.md"):  # of a topic that was renamed since the last build
        if page.name not in topics:
            page.unlink()
    put(folder / "benchmark_data.md", site_links(data))
    for group, rows in groups.items():
        put(folder / "summary" / f"{slug(group)}.md", group_table(rows, addresses))
    put(folder / "summary" / "counts.md", counts_table(groups))


if __name__ == "__main__":
    before = RECORD.read_text(encoding="utf-8")
    after = with_contents(before)
    if after != before:
        RECORD.write_text(after, encoding="utf-8")
    print("VALIDATION.md: the contents", "written again" if after != before else "are up to date")
