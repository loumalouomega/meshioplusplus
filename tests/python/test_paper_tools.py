"""The scripts behind ``paper/`` (roadmap section 14): what the checks of the text and
of the bibliography catch, the comparison's digests, and that the committed numbers and
tables are the ones the committed results give."""

import importlib.util
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
if not (ROOT / "paper").is_dir():
    pytest.skip("the paper is not in this tree", allow_module_level=True)


def _load(path):
    name = "_paper_" + path.stem
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


check_paper = _load(ROOT / "tools" / "check_paper.py")
check_bib = _load(ROOT / "tools" / "check_bib.py")
numbers = _load(ROOT / "tools" / "gen_paper_numbers.py")


def test_the_text_passes():
    log = ROOT / "paper" / "main.log"
    found = [p for p in check_paper.problems(ROOT / "paper") if str(log.name) not in p]
    assert found == []


@pytest.mark.parametrize("script", ["gen_paper_numbers.py", "check_bib.py"])
def test_committed_files_are_current(script):
    option = "--check" if script.startswith("gen") else "--offline"
    subprocess.run([sys.executable, ROOT / "tools" / script, option], check=True)


def test_a_number_in_the_prose_is_found():
    text = (
        "It has \\Formats{} formats % 12\nin C++20, or 117 \\cite{a1}, \\cref{fig:2}."
    )
    (found,) = check_paper.check_numbers("s", text)
    assert "117" in found


def test_references_need_a_target_and_a_use():
    text = "\\cref{fig:a,tab:x} \\cite{known,unknown} \\label{fig:a} \\label{fig:b}"
    found = list(check_paper.check_references(text, "@misc{known,\n}\n@misc{idle,\n}"))
    assert [p.rsplit(": ", 1)[1] for p in found] == [
        "tab:x",
        "unknown",
        "idle",
        "fig:b",
    ]


def test_abstract_is_measured_as_arxiv_shows_it():
    values = {"Many": "1{,}234"}
    plain = check_paper.plain("We have \\Many{} at\n \\url{https://a.b/c}.", values)
    assert plain == "We have 1,234 at https://a.b/c."
    assert list(check_paper.check_abstract(plain)) == []
    assert len(list(check_paper.check_abstract("é" * 2000 + "\\x"))) == 3


def test_a_claim_is_made_once_and_where_the_table_says():
    table = "| C1 | a | b | c | d | `one` |\n| C2 | a | b | c | d | `two` |\n"
    good = {"one": "% claim: C1", "two": "% claim: C2"}
    assert list(check_paper.check_claims(table, good)) == []
    assert len(list(check_paper.check_claims(table, {"one": "% claim: C2"}))) == 3


def test_log_problems():
    log = "LaTeX Warning: Reference `x' on page 1 undefined on input line 3.\n"
    log += (
        "Overfull \\hbox (1.2pt too wide) in a\nOverfull \\hbox (9.5pt too wide) in b\n"
    )
    assert len(list(check_paper.check_log(log))) == 2


def test_bibliography_is_compared_with_the_registered_record():
    (entry,) = check_bib.entries(
        "@article{k,\n  title = {{TetGen}, a {D}elaunay-Based Generator},\n"
        "  author = {Si, Hang},\n  year = {2015},\n  doi = {10.1/x}\n}\n"
    ).values()
    assert list(check_bib.missing("k", entry)) == []
    record = {"title": "TetGen, a Delaunay-based generator: part one"}
    record["issued"] = {"date-parts": [[2015, 2]]}
    assert list(check_bib.differences("k", entry, record)) == []
    other = {"title": ["Something else"], "issued": {"date-parts": [[2014]]}}
    assert len(list(check_bib.differences("k", entry, other))) == 2
    assert len(list(check_bib.missing("k", {"type": "misc"}))) == 4


LISTED = (
    '- <a id="hu-et-al-2020"></a>**Hu et al. 2020**: Y. Hu, T. Schneider and D. Zorin, '
    "*Fast tetrahedral meshing*, ACM TOG 39(4), 117, 2020. "
    "[doi:10.1/a(1)](https://doi.org/10.1/a%281%29)."
)


def test_the_registrys_spelling_of_a_title_is_understood():
    entry = {"title": "{3-D} meshes, Bowyer–Watson", "year": "2002"}
    # U+2010, HTML and a record whose date is null, as doi.org sends them
    record = {
        "title": "<i>3\u2010D</i> meshes, Bowyer-Watson",
        "issued": {"date-parts": [[None]]},
    }
    assert list(check_bib.differences("k", entry, record)) == []


def test_the_documentations_references_are_read():
    found, wrong = check_bib.markdown_entries(f"# References\n\n{LISTED}\n")
    assert not wrong
    assert found["Hu et al. 2020"]["doi"] == "10.1/a(1)"
    assert found["Hu et al. 2020"]["title"] == "Fast tetrahedral meshing"
    for bad in (LISTED.replace("hu-et", "hu"), LISTED.replace(", 2020.", "."), "- x"):
        assert check_bib.markdown_entries(bad)[1]
    assert any(
        "twice" in w for w in check_bib.markdown_entries(f"{LISTED}\n{LISTED}")[1]
    )


def test_a_mention_without_an_entry_is_found(tmp_path):
    found, _ = check_bib.markdown_entries(LISTED)
    page = tmp_path / "page.md"
    page.write_text(
        "As Hu, Schneider and Zorin (2020) and Hu et al. 2020 do, with Abaqus 2023 in\n"
        "July and August 2026; `Foo and Bar 1999`.\n",
        encoding="utf-8",
    )
    assert not list(check_bib.unlisted(found, tmp_path))
    page.write_text("Hu et al.'s 2017 and Klingner and Shewchuk 2007, Hu 2018.\n")
    assert len(list(check_bib.unlisted(found, tmp_path))) == 3


def test_committed_numbers_are_read_back():
    text = numbers.numbers_tex(numbers.committed("\\newcommand{\\Count}{4{,}800}"))
    assert "\\newcommand{\\Count}{4{,}800}" in text


def test_comparison_digests_must_not_depend_on_threads():
    compare = _load(ROOT / "benchmark" / "compare.py")
    rows = [
        {"size": "S", "row": "smooth", "threads": t, "digest": d}
        for t, d in ((1, "a"), (2, "a"), (4, "b"))
    ]
    compare.check_digests(rows[:2])
    with pytest.raises(SystemExit, match="thread count"):
        compare.check_digests(rows)
