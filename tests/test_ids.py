"""Every convention ID cited in the repository is defined in docs/conventions.md.

The library numbers its conventions L-01, L-02, ...; it has no decision (D), problem (P)
or bug (B) numbers, so any such ID found is an error.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONVENTIONS = ROOT / "docs" / "conventions.md"
ID_RE = re.compile(r"(?<![A-Za-z0-9_-])([DPBL])-(\d{2})(?![0-9])")
HEADING_RE = re.compile(r"^#+\s+(L-\d{2})\b", re.M)
SCANNED = ["wds_astropy_table", "tests", "docs", "example", "README.md", "CHANGELOG.md",
           "pyproject.toml"]
SUFFIXES = {".py", ".md", ".txt", ".toml", ".dot", ".cfg", ".ecsv"}


def _files():
    for name in SCANNED:
        p = ROOT / name
        if p.is_file():
            yield p
        elif p.is_dir():
            for f in sorted(p.rglob("*")):
                if f.is_file() and f.suffix in SUFFIXES and "__pycache__" not in f.parts:
                    yield f


def test_conventions_headings_numbered_in_order():
    ids = HEADING_RE.findall(CONVENTIONS.read_text(encoding="utf-8"))
    assert ids == [f"L-{i:02d}" for i in range(1, len(ids) + 1)]
    assert len(ids) == 11


def test_every_cited_id_is_defined():
    defined = set(HEADING_RE.findall(CONVENTIONS.read_text(encoding="utf-8")))
    bad = []
    for f in _files():
        for i, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            for m in ID_RE.finditer(line):
                if m.group(0) not in defined:
                    bad.append(f"{f.relative_to(ROOT)}:{i}: {m.group(0)}")
    assert not bad, "\n".join(bad)
