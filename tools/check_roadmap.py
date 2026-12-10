#!/usr/bin/env python3
"""Lint ``doc/roadmap.md`` against the rules its "How this file works" section states.

Hard checks (exit status 1):

* numbers are unique: no two headings, and no two bold item labels, share one;
* retired numbers are not reused: ``tools/roadmap_retired.txt`` lists the numbers
  of closed sections and items, and a heading or label may not take one;
* every open ``###``/``####`` item that holds no sub-headings carries an effort
  letter (``S``, ``M``, ``L``, ``XL``, or a range such as ``M–L``);
* prose is one line per paragraph: a paragraph line is not continued on the next;
* there is no raw ``$...$`` math outside code spans (the docs site has no math plugin);
* each open item has the *State today*, *Steps* and *Done when* blocks the file
  asks for, unless ``tools/roadmap_lint_baseline.txt`` lists it (the debt to burn
  down; the file only shrinks).

Usage: ``python tools/check_roadmap.py [--list-incomplete] [path]``.
"""

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT = ROOT / "doc" / "roadmap.md"
RETIRED = ROOT / "tools" / "roadmap_retired.txt"
BASELINE = ROOT / "tools" / "roadmap_lint_baseline.txt"

HEADING = re.compile(r"^(#{2,4}) (\d+(?:\.\d+)*)\.? (.*)$")
LABEL = re.compile(r"^\s*- \*\*(\d+(?:\.\d+)+)(?:[ *]|\.(?:\s|\*))")
EFFORT = re.compile(
    r"\*\*(?:XS|S|M|L|XL)(?:[–-](?:XS|S|M|L|XL))?(?:,[^*]*|\s+each)?\*\*"
)
MATH = re.compile(r"\$[^$\s][^$]*\$")
# Sections that record decisions or reference tables rather than open work.
NO_BLOCKS = {"7", "12"}
# Headings whose labelled sub-items (each with its own effort letter and
# *Remaining* clause) are the units of work; the heading itself holds no steps.
GROUPS = {"2.2", "2.3.9", "3.11", "3.15", "3.16", "3.17", "4.1"}
BLOCKS = {
    "state": re.compile(
        r"\*\*(State today|Current state)[^*]*\*\*|\*State today", re.I
    ),
    "steps": re.compile(
        r"\*\*(Steps|Remaining steps|Decisions to take)[^*]*\*\*", re.I
    ),
    "done": re.compile(r"\*\*Done when[^*]*\*\*", re.I),
}


def strip_code(line):
    return re.sub(r"`[^`]*`", "", line)


def load_list(path):
    if not path.exists():
        return set()
    out = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.add(line)
    return out


def parse_items(lines):
    """Return a list of (number, level, title, first_line, last_line, has_children)."""
    heads = []
    for i, line in enumerate(lines):
        m = HEADING.match(line)
        if m:
            heads.append((m.group(2), len(m.group(1)), m.group(3), i))
    items = []
    for k, (num, level, title, i) in enumerate(heads):
        end = len(lines)
        has_children = False
        for num2, level2, _t, j in heads[k + 1 :]:
            if level2 <= level:
                end = j
                break
            has_children = True
        items.append((num, level, title, i, end, has_children))
    return items


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("path", nargs="?", default=str(DEFAULT))
    ap.add_argument(
        "--list-incomplete",
        action="store_true",
        help="print every open item missing a block",
    )
    args = ap.parse_args(argv)
    text = Path(args.path).read_text(encoding="utf-8")
    lines = text.split("\n")
    problems = []
    retired = load_list(RETIRED)
    baseline = load_list(BASELINE)

    in_fence = False
    seen = {}
    items = parse_items(lines)
    for num, level, title, i, _end, _c in items:
        if num in seen:
            problems.append(f"line {i + 1}: number {num} repeats line {seen[num] + 1}")
        seen[num] = i
        if num in retired:
            problems.append(f"line {i + 1}: {num} is retired and cannot be reused")
    labels = {}
    for i, line in enumerate(lines):
        if line.startswith("```"):
            in_fence = not in_fence
        if in_fence:
            continue
        m = LABEL.match(line)
        if m:
            n = m.group(1)
            if n in labels:
                problems.append(f"line {i + 1}: label {n} repeats line {labels[n] + 1}")
            labels[n] = i
            if n in retired:
                problems.append(
                    f"line {i + 1}: label {n} is retired and cannot be reused"
                )

    # prose, math
    in_fence = False
    for i, line in enumerate(lines):
        if line.startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        if MATH.search(strip_code(line)):
            problems.append(
                f"line {i + 1}: raw $...$ math (write Unicode or a code span)"
            )
        nxt = lines[i + 1] if i + 1 < len(lines) else ""
        if (
            line.strip()
            and nxt.strip()
            and not line.lstrip().startswith(("|", "#", "!", "<", ">", "---"))
            and not nxt.lstrip().startswith(
                ("-", "*", "|", "#", "!", "<", ">", "```", "---", "1.", "2.")
            )
            and not re.match(r"^\s*\d+\. ", nxt)
            and not nxt.startswith(" ")
            and not line.rstrip().endswith("  ")
            and nxt[:1].islower()
        ):
            problems.append(
                f"line {i + 1}: paragraph continues on the next line (one line per paragraph)"
            )

    # per-item checks
    incomplete = []
    for num, level, title, i, end, has_children in items:
        top = num.split(".")[0]
        if level < 3 or has_children or top in NO_BLOCKS or num in GROUPS:
            continue
        if re.search(r"Considered, not queued|Non-goals", title):
            continue
        body = "\n".join(lines[i:end])
        if not EFFORT.search(body):
            problems.append(f"line {i + 1}: {num} has no effort letter")
        missing = [k for k, rx in BLOCKS.items() if not rx.search(body)]
        if (
            "steps" in missing
            and len(re.findall(r"^\s*- \*\*\d+\.\d+\.\d+", body, re.M)) >= 2
        ):
            missing.remove("steps")
        if missing and num not in baseline:
            incomplete.append((num, i + 1, missing))
        if num in baseline and not missing:
            problems.append(
                f"line {i + 1}: {num} is complete; drop it from tools/roadmap_lint_baseline.txt"
            )
    if args.list_incomplete:
        for num, ln, miss in incomplete:
            print(f"{num} (line {ln}): missing {', '.join(miss)}")
    for num, ln, miss in incomplete:
        problems.append(
            f"line {ln}: {num} lacks {', '.join(miss)} (add it, or list the item in the baseline)"
        )

    for p in problems:
        print(p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
