#!/usr/bin/env python3
"""Check the text of the paper (``paper/``, roadmap 14.6.4).

    python tools/check_paper.py
    python tools/check_paper.py --abstract   # the abstract as plain text, for arXiv

Without LaTeX: every reference and citation has its target, every figure and table is
referred to, every entry of the bibliography is cited, no number is typed into the
prose (``paper/numbers.tex`` has them), the abstract fits arXiv, and each claim of
``paper/CLAIMS.md`` is marked ``% claim: C1`` in the one section its row names. After a
build, also that ``main.log`` has no undefined reference and no line that sticks out.
Standard library only.
"""

from __future__ import annotations

import pathlib
import re
import sys

PAPER = pathlib.Path(__file__).resolve().parents[1] / "paper"
ABSTRACT_LIMIT = 1920  # characters, arXiv
OVERFULL_LIMIT = 5.0  # points

# Digits that are part of a name.
NAMES = ("C++20", "HDF5", "Open3D", "version~3")
# Commands whose arguments are not prose.
NOT_PROSE = (
    "begin|bibliography|bibliographystyle|cite|cref|graphicspath|includegraphics|"
    "input|label|linewidth|setlength|texttt|url|vspace"
)


def uncommented(text):
    return re.sub(r"(?<!\\)%.*", "", text)


def prose(text):
    """`text` without comments, listings, code, and the arguments of layout commands."""
    text = uncommented(text)
    text = re.sub(r"\\begin\{lstlisting\}.*?\\end\{lstlisting\}", "", text, flags=re.S)
    text = re.sub(r"\\begin\{tabular\}\{.*\}", "", text)
    argument = r"(?:\[[^\]]*\]|\{[^{}]*\})"
    return re.sub(rf"\\(?:{NOT_PROSE})\b{argument}*", "", text)


def keys(text, command):
    """The comma-separated arguments of every ``\\command``."""
    found = re.findall(rf"\\{command}(?:\[[^\]]*\])?\{{([^}}]*)\}}", text)
    return {key.strip() for group in found for key in group.split(",")}


def macros(text):
    return dict(re.findall(r"\\newcommand\{\\(\w+)\}\{(.*)\}", text))


def plain(text, values):
    """LaTeX as the plain text arXiv's form wants."""
    for _ in range(2):
        text = re.sub(
            r"\\(\w+)(\{\})?",
            lambda m: values.get(m.group(1), m.group(0)).replace("{,}", ","),
            text,
        )
    text = re.sub(r"\\url\{([^}]*)\}", r"\1", text)
    return " ".join(text.split())


def check_references(text, bib):
    labels, used = keys(text, "label"), keys(text, "cref") | keys(text, "ref")
    entries = set(re.findall(r"^@\w+\{(\w+),", bib, re.M))
    cited = keys(text, "cite")
    yield from (f"reference to a missing label: {k}" for k in sorted(used - labels))
    yield from (f"citation of a missing entry: {k}" for k in sorted(cited - entries))
    yield from (f"entry never cited: {k}" for k in sorted(entries - cited))
    for label in sorted(labels - used):
        if label.startswith(("fig:", "tab:")):
            yield f"never referred to in the text: {label}"


def check_numbers(name, text):
    text = prose(text)
    for known in NAMES:
        text = text.replace(known, "")
    for number in re.finditer(r"\d[\d.,]*", text):
        around = text[max(0, number.start() - 30) : number.end() + 15]
        yield f"{name}: a number typed into the prose: '{' '.join(around.split())}'"


def check_abstract(text):
    if len(text) > ABSTRACT_LIMIT:
        yield f"the abstract has {len(text)} characters, arXiv takes {ABSTRACT_LIMIT}"
    if not text.isascii():
        yield "the abstract is not plain ASCII"
    if "\\" in text:
        yield "the abstract uses a command that arXiv's form would show as it is"


def check_claims(table, sections):
    rows = re.findall(r"^\| (C\d+) \|.*\| `(\w+)` \|$", table, re.M)
    marks = [
        (claim, name)
        for name, text in sections.items()
        for claim in re.findall(r"% claim: (C\d+)", text)
    ]
    for row in rows:
        if marks.count(row) != 1:
            yield f"claim {row[0]} is marked {marks.count(row)} times in {row[1]}"
    for mark in marks:
        if mark not in rows:
            yield f"claim {mark[0]} is marked in {mark[1]}, which CLAIMS.md does not say"


def check_log(log):
    for line in sorted(set(re.findall(r".*Warning: .*undefined.*", log))):
        yield f"main.log: {line}"
    for excess, where in re.findall(r"Overfull \\hbox \(([\d.]+)pt[^)]*\)(.*)", log):
        if float(excess) > OVERFULL_LIMIT:
            yield f"main.log: a line is {excess} pt too wide{where}"


def plain_abstract(paper):
    numbers = (paper / "numbers.tex").read_text(encoding="utf-8")
    return plain((paper / "abstract.tex").read_text(encoding="utf-8"), macros(numbers))


def problems(paper):
    def read(path):
        return path.read_text(encoding="utf-8")

    sections = {p.stem: read(p) for p in sorted((paper / "sections").glob("*.tex"))}
    tables = [read(p) for p in sorted((paper / "tables").glob("*.tex"))]
    abstract = read(paper / "abstract.tex")
    everything = "\n".join([*sections.values(), *tables, abstract])
    yield from check_references(uncommented(everything), read(paper / "references.bib"))
    for name, text in {"abstract": abstract, **sections}.items():
        yield from check_numbers(name, text)
    yield from check_abstract(plain_abstract(paper))
    yield from check_claims(read(paper / "CLAIMS.md"), sections)
    log = paper / "main.log"
    if log.exists():
        yield from check_log(log.read_text(encoding="utf-8", errors="replace"))


def main():
    if sys.argv[1:] == ["--abstract"]:
        print(plain_abstract(PAPER))
        return 0
    found = list(problems(PAPER))
    for problem in found:
        print(problem)
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
