"""Every number in README.md and report/report.html must match figures/results.json.

How a number is tied to its source:
* in Markdown, put an HTML comment right after it: ``0.52<!--r:lokoja.as_set_up.2022-10-13.csi-->``
* in HTML, wrap it: ``<span data-r="lokoja.as_set_up.2022-10-13.csi">0.52</span>``

The comparison uses the precision shown: "0.52" passes if the value rounds to 0.52. Optional
operators after a second colon (Markdown) or in data-op (HTML): ``lt`` (value < shown),
``gt`` (value > shown), ``oom`` (same order of magnitude, for numbers like 1e-15) and ``about``
(rounded to the shown figures: "135,000" for 135,408).

A second test fails on any number in the prose that has no annotation, except years, dates,
list markers, angles and the digits inside names (Sentinel-1, GLO-30, C++17, ...). Notation is
exempt too: code in Markdown, and in HTML the equation blocks, ``<span class="m">`` formulas and
exponents. The reference list in the report is exempt. Regenerate results with
scripts/collect_results.py; never type them.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = json.loads((ROOT / "figures" / "results.json").read_text(encoding="utf-8"))
DOCS = [ROOT / "README.md", ROOT / "report" / "report.html"]

# A sign belongs to the number only after a space or an opening bracket: in "46-70" the dash is
# a range, not a minus.
NUMBER = r"(?:(?<![\w>)\]])[-+−])?\d[\d,]*(?:\.\d+)?(?:e[-+]?\d+)?"
MD_CLAIM = re.compile(rf"({NUMBER})<!--r:([\w.\-]+)(?::(\w+))?-->")
HTML_CLAIM = re.compile(r'<span data-r="([\w.\-]+)"(?: data-op="(\w+)")?>(.*?)</span>')
MONTHS = r"(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)[a-z]*"
ALLOWED_NAMES = [  # names with digits in them, and definitions
    "Sentinel-1A",
    "Sentinel-1",
    "GLO-30",
    "WorldDEM-30",
    "C++17",
    "UTM 32N",
    "EPSG:32632",
    "FABDEM v1-2",
    "v1-2",
    "GEOGloWS v2",
    "v2",
    "v1.4",
    "v1.5",
    "1D",
    "2D",
    "L1",
    "OpenMP 2.0",
    "pybind11",
    "WorldCover 10 m",
    "activation 777",
    "x86",
    "3.11+",
    "Python 3.11",
    "Python 3.13",
    "ESA WorldCover 10 m 2021",
    "WorldCover 2021",
    "Visual Studio 2022",
    "Windows 11",
    "v0.1.0",
    "IEEE 754",
    "CC BY 4.0",
    "CC BY-NC-SA 4.0",
    # definitions, not results
    "1 is perfect",
    "above 1",
]


def displayed_value(text: str) -> tuple[float, int]:
    """Parse '1,234.5' / '0.52' / '1e-15' / '10<sup>-15</sup>'; return (value, decimals)."""
    text = text.replace("&minus;", "-").replace("−", "-").strip()
    sup = re.fullmatch(r"10<sup>([-+−]?\d+)</sup>", text)
    if sup:
        return 10.0 ** int(sup.group(1).replace("−", "-")), 0
    plain = text.replace(",", "")
    decimals = len(plain.split(".")[1].split("e")[0]) if "." in plain else 0
    return float(plain), decimals


def matches(value: float, shown: str, op: str | None) -> bool:
    target, decimals = displayed_value(shown)
    if op == "lt":
        return value < target
    if op == "gt":
        return value > target
    if op == "oom":
        return value > 0 and math.floor(math.log10(value)) == math.floor(math.log10(target))
    if op == "about" and decimals == 0:
        digits = str(int(target))
        return round(value, -(len(digits) - len(digits.rstrip("0")))) == target
    return abs(round(value, decimals) - target) <= 10 ** (-decimals) * 1e-6 + 1e-12


def claims(path: Path):
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".md":
        for m in MD_CLAIM.finditer(text):
            yield m.group(2), m.group(1), m.group(3)
    else:
        for m in HTML_CLAIM.finditer(text):
            yield m.group(1), m.group(3), m.group(2)


@pytest.mark.parametrize("path", DOCS, ids=lambda p: p.name)
def test_every_annotated_number_matches_the_results(path):
    found = list(claims(path))
    assert found, f"no annotated numbers in {path.name}"
    wrong = []
    for key, shown, op in found:
        if key not in RESULTS:
            wrong.append(f"{key}: not in figures/results.json")
            continue
        value = RESULTS[key]["value"]
        if not matches(float(value), shown, op):
            wrong.append(f"{key}: document says {shown!r}, results say {value!r}")
    assert not wrong, "numbers that drifted from figures/results.json:\n" + "\n".join(wrong)


def prose(path: Path) -> str:
    """The document's visible text with annotated numbers, code, links and markup removed."""
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".md":
        text = MD_CLAIM.sub(" ", text)
        text = re.sub(r"<!--.*?-->", " ", text, flags=re.DOTALL)
        text = re.sub(r"^ {4}.*$", " ", text, flags=re.MULTILINE)  # indented code blocks
        text = re.sub(r"`[^`]*`", " ", text)  # inline code
        text = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", text)  # keep link text, drop target
        text = re.sub(r"^\s*\d+\.\s", " ", text, flags=re.MULTILINE)  # numbered list markers
    else:
        text = text.split("<h2>References</h2>")[0]
        text = re.sub(r"<style>.*?</style>", " ", text, flags=re.DOTALL)
        text = re.sub(r'<div class="eq">.*?</div>', " ", text, flags=re.DOTALL)  # equations
        text = re.sub(r'<span class="m">.*?</span>', " ", text, flags=re.DOTALL)  # inline formulas
        text = HTML_CLAIM.sub(" ", text)
        text = re.sub(r"<sup>.*?</sup>", " ", text)  # exponents
        text = re.sub(r"\d+&deg;", " ", text)  # angles
        text = re.sub(r"<(?:img|a)\b[^>]*>", " ", text)
        text = re.sub(r"<[^>]+>", " ", text)
        text = re.sub(r"^\s*\d+\.\s", " ", text, flags=re.MULTILINE)
        text = re.sub(r"&\w+;", " ", text)
    text = re.sub(r"https?://\S+", " ", text)
    text = re.sub(r"\b(?:doi:)?10\.\d{4,9}/[^\s),;]+", " ", text)  # DOIs are identifiers
    for name in sorted(ALLOWED_NAMES, key=len, reverse=True):
        text = text.replace(name, " ")
    text = re.sub(rf"\b\d{{1,2}}\s+{MONTHS}(?:\s+\d{{4}})?", " ", text)  # 13 Oct, 6 Nov 2022
    text = re.sub(rf"\b{MONTHS}\s+\d{{4}}", " ", text)  # November 2026
    text = re.sub(r"\b(?:19|20)\d{2}\b", " ", text)  # years
    text = re.sub(r"\b(?:Figure|Fig\.|section|Section|Part|question|questions)\s+\d+", " ", text)
    return text


@pytest.mark.parametrize("path", DOCS, ids=lambda p: p.name)
def test_no_number_without_a_source(path):
    loose = sorted(set(re.findall(r"(?<![\d.,])\d[\d,]*(?:\.\d+)?", prose(path))))
    assert not loose, (
        f"numbers in {path.name} not tied to figures/results.json (annotate them, see this "
        f"file's docstring): {loose}"
    )


def test_results_record_their_sources():
    for key, entry in RESULTS.items():
        assert set(entry) == {"value", "source"} and entry["source"], key
