"""The validation record leads where it says: VALIDATION.md's contents, its links, and the sections named in the code.

VALIDATION.md is the front page; its sections are in validation/record/, a file per topic (docs/validation.py).
"""

import importlib.util
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "phofo_sim" / "benchmarks" / "BENCHMARK_DATA.md"

spec = importlib.util.spec_from_file_location("docs_validation", ROOT / "docs" / "validation.py")
validation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(validation)

RECORD = [validation.RECORD, *sorted(validation.TOPICS.glob("*.md"))]


def read(path):
    return path.read_text(encoding="utf-8")


def test_the_contents_list_every_section():
    record = read(validation.RECORD)
    assert validation.with_contents(record) == record, "run: python docs/validation.py"


def test_the_site_can_show_the_record(tmp_path):
    """The documentation's build writes its pages from the record, and stops at a status the summary does not define.

    The checks of a pull request do not build the documentation, so it would only fail after the merge.
    """
    validation.write(tmp_path)
    assert (tmp_path / "record.md").exists()


def test_every_link_of_the_record_leads_somewhere():
    """The files that the record and the benchmark data link to exist, and have the heading a link names."""
    anchors = {path: {anchor for _, _, anchor in validation.headings(read(path))} for path in [*RECORD, DATA]}
    broken = []
    for path in anchors:
        for link in re.findall(r"\]\(([^)\s]+)\)", read(path)):
            if link.startswith("http"):
                continue
            name, _, anchor = link.partition("#")
            target = (path.parent / name).resolve() if name else path
            if not target.exists() or (anchor and target in anchors and anchor not in anchors[target]):
                broken.append(f"{path.name}: {link}")
    assert not broken, "\n".join(broken)


def test_every_section_named_in_the_code_exists():
    """VALIDATION.md, "Mie sphere" in a docstring or a comment names a heading, or the bold start of a paragraph.

    A shortened name ("Mie sphere Q", or "Complex coupling: …" for several) is enough if it is part of one.
    """

    def plain(text):
        return re.sub(r"[`\\*]|\s+(?=\s)", "", re.sub(r"\s+", " ", text)).lower().strip(" .,…")

    places = [title for path in RECORD for _, title, _ in validation.headings(read(path))]
    places += [bold for path in RECORD for bold in re.findall(r"\*\*(.+?)\*\*", read(path), flags=re.S)]
    places = [plain(place) for place in places]
    files = [path for folder in ("phofo_sim", "tests", "docs") for path in (ROOT / folder).rglob("*.*")]
    files = [path for path in files if path.suffix in {".py", ".md", ".toml", ".rst"} and "_build" not in path.parts]
    files += [ROOT / "README.md", ROOT / "CHANGELOG.md", *(ROOT / "examples").rglob("*.ipynb")]
    named, missing = 0, []
    for path in files:
        if path == Path(__file__).resolve() or validation.HERE / "validation" in path.parents:
            continue
        # one line, without the comment marks and the quotes of a notebook's lines
        text = re.sub(r'(?:\\n",)?\n\s*(?:[#*]|")?\s*', " ", read(path)).replace('\\"', '"')
        for name in re.findall(r'VALIDATION\.md`*,? "([^"]+)"', text):
            named += 1
            if not any(plain(name) in place for place in places):
                missing.append(f"{path.relative_to(ROOT)}: {name}")
    assert named > 100  # the search still finds them
    assert not missing, "\n".join(missing)
