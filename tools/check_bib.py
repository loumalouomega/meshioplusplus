#!/usr/bin/env python3
"""Compare a bibliography with the DOI registry: the paper's, or the documentation's.

    python tools/check_bib.py [--offline] [FILE.bib | doc/references.md]

Every entry needs a title, a year and an author, and a DOI or an address. Each DOI is
resolved at doi.org, which answers with the registered record, and the title and year
are compared with the entry's. A DOI that does not exist or belongs to something else is
an error; one that could not be asked for is reported and is not. ``--offline`` checks
the fields alone. For ``doc/references.md`` it also checks that the lines have its form
and order, and that every work the pages beside it mention by author and year has an
entry. Standard library only.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request

BIB = pathlib.Path(__file__).resolve().parents[1] / "paper" / "references.bib"
RECORD = "application/vnd.citationstyles.csl+json"


def entries(text):
    """{key: {"type": ..., field: value}} of a BibTeX file with one field a line."""
    found = {}
    for kind, key, body in re.findall(r"^@(\w+)\{(\w+),\n(.*?)^\}", text, re.M | re.S):
        fields = re.findall(r"^\s*(\w+)\s*=\s*\{(.*)\},?\s*$", body, re.M)
        found[key] = {"type": kind, **{name.lower(): value for name, value in fields}}
    return found


# One line of doc/references.md: key, authors, title, venue and year, links.
LINE = re.compile(
    r'- <a id="(?P<anchor>[a-z0-9-]+)"></a>\*\*(?P<key>[^*]+ (?P<year>\d{4})[a-z]?)\*\*: '
    r"(?P<author>[^*]+), \*(?P<title>[^*]+)\*, (?:.+, )?(?P=year)\.(?P<links>.*)"
)
SURNAME = r"(?:Van )?[A-Z\u00c0-\u00de][\w'\u2019-]*\w"
MENTION = re.compile(
    rf"(?<![\w*.])(?P<who>{SURNAME}(?:, {SURNAME})*,? (?:and|&) {SURNAME}|"
    rf"{SURNAME}(?: et al\.)?)(?:['\u2019]s)?,?(?: | \()(?P<year>(?:19[5-9]|20[0-4])\d)"
    r"(?P<suffix>[bc]?)(?![\w-]|\.\d)"
)
MONTHS = (
    "January February March April May June July August September October November "
    "December"
).split()


def plain(text):
    text = unicodedata.normalize("NFKD", text)
    return "".join(c for c in text if not unicodedata.combining(c))


def anchor(key):
    """The id of an entry: ``Aubry and L\u00f6hner 2008`` is ``aubry-and-lohner-2008``."""
    return re.sub(r"[^a-z0-9]+", "-", plain(key).lower()).strip("-")


def markdown_entries(text):
    """(entries, errors) of doc/references.md, in the form ``entries`` gives."""
    found, wrong = {}, []
    for line in text.splitlines():
        if not line.startswith("- "):
            continue
        match = LINE.fullmatch(line)
        if not match:
            wrong.append(f"not an entry's form: {line[:80]}")
            continue
        key = match["key"]
        if match["anchor"] != anchor(key):
            wrong.append(f"{key}: the anchor should be '{anchor(key)}'")
        if key in found:
            wrong.append(f"{key}: twice")
        entry = {k: match[k] for k in ("title", "year", "author")}
        for kind, address in re.findall(
            r"\]\(https://(doi|arxiv)\.org/(\S+?)\)(?:[,.]|$)", match["links"]
        ):
            address = urllib.parse.unquote(address)
            entry["doi" if kind == "doi" else "url"] = address
        found[key] = entry
    order = [plain(key).lower() for key in found]
    wrong += [f"{b}: out of order" for a, b in zip(order, order[1:]) if a > b]
    return found, wrong


def mentions(text):
    """The works a page names by author and year, as keys of doc/references.md."""
    fenced = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            fenced = not fenced
        if fenced:
            continue
        for match in MENTION.finditer(re.sub(r"`[^`]*`", "`", line)):
            who = re.sub("['\u2019]s$", "", match["who"])
            names = re.split(r",? (?:and|&) |, ", who)
            if names[-1] in MONTHS:
                continue
            who = f"{names[0]} et al." if len(names) > 2 else " and ".join(names)
            yield f"{who} {match['year']}{match['suffix']}"


def unlisted(found, folder):
    """Mentions in ``folder`` without an entry. A lone capitalised word before a year
    is a mention only when it is a surname the list knows: others are products."""
    surnames = {re.match(SURNAME, key)[0] for key in found if re.match(SURNAME, key)}
    for page in sorted(folder.rglob("*.md")):
        if page.name == "references.md" or "node_modules" in page.parts:
            continue
        if "roadmap" in str(page.relative_to(folder)):
            continue
        for key in sorted(set(mentions(page.read_text(encoding="utf-8")))):
            lone = not re.search(r" (and|et al\.) ", key)
            if key not in found and not (
                lone and key.rsplit(" ", 1)[0] not in surnames
            ):
                yield f"{page.relative_to(folder)}: {key} is not in references.md"


def words(title):
    """A title as comparable words: no LaTeX, accents, case or punctuation."""
    title = re.sub(
        r"\\.|[{}]|</?[a-zA-Z][^>]*>", "", title
    )  # LaTeX and the registry's HTML
    title = unicodedata.normalize("NFKD", title)
    # the registry writes U+2010 and dashes, which ASCII folding would drop, joining words
    title = "".join(" " if unicodedata.category(c) == "Pd" else c for c in title)
    title = title.encode("ascii", "ignore").decode()
    return re.findall(r"[a-z0-9]+", title.lower())


# Records whose own title is misspelled, by DOI: the entry keeps the right spelling.
REGISTERED = {
    "10.1002/nme.1620240206": "A simple error estimator and adaptive procedure for "
    "practical engineerng analysis",
}


def same_title(mine, theirs):
    """Equal, or one is the other without its subtitle."""
    a, b = words(mine), words(theirs)
    short = min(len(a), len(b))
    return bool(short) and a[:short] == b[:short]


def missing(key, entry):
    for field in ("title", "year", "author"):
        if not entry.get(field):
            yield f"{key}: no {field}"
    if not any(entry.get(field) for field in ("doi", "url", "isbn")):
        yield f"{key}: no DOI, address or ISBN"


def differences(key, entry, record):
    title = record.get("title") or ""
    title = title[0] if isinstance(title, list) else title
    if not (
        same_title(entry["title"], title) or title == REGISTERED.get(entry.get("doi"))
    ):
        yield f"{key}: the DOI is registered for '{title}'"
    # A paper may be online a year before its issue, so any registered date will do.
    dates = [record.get(k) for k in ("issued", "published-print", "published-online")]
    years = {d["date-parts"][0][0] for d in dates if d and d.get("date-parts")}
    years = {str(year) for year in years if year}  # a record may hold [[null]]
    if years and entry["year"] not in years:
        yield f"{key}: {entry['year']}, registered as {', '.join(sorted(years))}"


def fetch(doi):
    request = urllib.request.Request(
        f"https://doi.org/{doi}", headers={"Accept": RECORD, "User-Agent": "check-bib"}
    )
    with urllib.request.urlopen(request, timeout=30) as answer:
        return json.load(answer)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("file", nargs="?", type=pathlib.Path, default=BIB)
    parser.add_argument("--offline", action="store_true", help="check the fields only")
    args = parser.parse_args(argv)
    wrong, unasked, resolved = [], [], 0
    text = args.file.read_text(encoding="utf-8")
    listed = args.file.suffix == ".md"
    if listed:
        found, wrong = markdown_entries(text)
        wrong += unlisted(found, args.file.parent)
    else:
        found = entries(text)
    for key, entry in found.items():
        # a thesis or a workshop paper of the documentation may have no identifier
        lacks = [] if listed else list(missing(key, entry))
        wrong += lacks
        if args.offline or lacks or "doi" not in entry:
            continue
        try:
            wrong += differences(key, entry, fetch(entry["doi"]))
            resolved += 1
        except urllib.error.HTTPError as error:
            if error.code == 404:
                wrong.append(f"{key}: no such DOI: {entry['doi']}")
            else:
                unasked.append(f"{key}: doi.org answered {error.code}")
        except (OSError, ValueError) as error:
            unasked.append(f"{key}: {error}")
        time.sleep(0.5)
    for line in wrong:
        print(f"error: {line}")
    for line in unasked:
        print(f"not checked: {line}")
    print(f"{resolved} DOIs resolved, {len(unasked)} not checked, {len(wrong)} errors")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
