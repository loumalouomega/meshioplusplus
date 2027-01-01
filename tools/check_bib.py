#!/usr/bin/env python3
"""Compare the paper's bibliography with the DOI registry (roadmap 14.3.2).

    python tools/check_bib.py [--offline] [FILE.bib]

Every entry needs a title, a year and an author, and a DOI or an address. Each DOI is
resolved at doi.org, which answers with the registered record, and the title and year
are compared with the entry's. A DOI that does not exist or belongs to something else is
an error; one that could not be asked for is reported and is not. ``--offline`` checks
the fields alone. Standard library only.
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


def words(title):
    """A title as comparable words: no LaTeX, accents, case or punctuation."""
    title = re.sub(r"\\.|[{}]", "", title)
    title = unicodedata.normalize("NFKD", title).encode("ascii", "ignore").decode()
    return re.findall(r"[a-z0-9]+", title.lower())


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
    if not same_title(entry["title"], title):
        yield f"{key}: the DOI is registered for '{title}'"
    # A paper may be online a year before its issue, so any registered date will do.
    dates = [record.get(k) for k in ("issued", "published-print", "published-online")]
    years = {str(d["date-parts"][0][0]) for d in dates if d and d.get("date-parts")}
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
    for key, entry in entries(args.file.read_text(encoding="utf-8")).items():
        lacks = list(missing(key, entry))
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
