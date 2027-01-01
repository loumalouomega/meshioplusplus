# The paper

The manuscript that describes meshio++, with everything needed to rebuild it. It is a **draft**: the decisions in [DECISIONS.md](DECISIONS.md) are the authors' and are open, and the measurements are to be repeated at the version the paper will describe ([roadmap section 14](../doc/roadmap_details/14_paper.md)).

| File | What it is | Made by |
| --- | --- | --- |
| `main.tex`, `metadata.tex`, `abstract.tex`, `sections/` | The text. No count or measurement is typed in it. | hand |
| `references.bib` | The bibliography | hand, checked by `tools/check_bib.py` |
| `numbers.tex`, `tables/` | Every number of the text, and the tables | `tools/gen_paper_numbers.py` |
| `tools.csv` | The comparison of tools, with the source of each cell | hand |
| `figures/*.py`, `figures/*.pdf` | The plots and the gallery, from the results | `make figures` |
| `figures/layers.pdf`, `figures/groups.pdf` | The diagrams | `doc/diagrams/gen_diagrams.py --pdf` |
| `experiments/` | The [protocol](experiments/README.md), the script that runs it and the results | `experiments/run_all.sh` |
| `INHERITED.md` | What comes from meshio and meshlane, measured | `tools/measure_inheritance.py` |
| `CLAIMS.md` | Each claim, its evidence, its limit and its section | hand |
| `DECISIONS.md` | What the authors have to decide, with what is known about each | hand |
| `REVIEW.md`, `arxiv_metadata.md` | The checklist before posting, and what to enter on arXiv | hand |

## Building

pdfLaTeX, `latexmk`, and `rsvg-convert` for the diagrams; on Ubuntu `apt-get install latexmk texlive-latex-extra texlive-fonts-recommended lmodern librsvg2-bin chktex`.

```sh
make -C paper            # main.pdf
make -C paper check      # references, numbers in the prose, claims, freshness
make -C paper arxiv      # arxiv.tar.gz, compiled alone in an empty directory
make -C paper numbers    # numbers.tex and tables/
make -C paper figures PYTHON=<python with matplotlib and meshioplusplus>
```

`make figures` uses the packages of `requirements/paper.txt` and the release in `experiments/VERSION`, and the fonts Inter (the diagrams) and DejaVu Sans. With other versions the PDFs differ in their bytes, not in what they show.

## Rules for the text

- A count or a measurement is a macro of `numbers.tex`. `tools/check_paper.py` fails on a digit in the prose that is not a version in a name (`C++20`).
- A claim is in `CLAIMS.md` first, and is made in one section.
- A result where meshio++ is slower stays in its table.
- Sentences that interpret a table (section 8) are to be read against it again after each new run.
