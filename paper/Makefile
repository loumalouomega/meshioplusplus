# The paper: see README.md. Needs latexmk, pdfLaTeX and, for the diagrams, rsvg-convert.
PYTHON ?= python3
TEX := main.tex metadata.tex abstract.tex numbers.tex $(wildcard sections/*.tex tables/*.tex)
FIGURES := $(wildcard figures/*.pdf)
PLOTS := io_times scaling gallery
LATEXMK := latexmk -pdf -interaction=nonstopmode -halt-on-error
.PHONY: all numbers figures check arxiv clean

all: main.pdf

main.pdf: $(TEX) $(FIGURES) references.bib
	$(LATEXMK) main.tex

numbers:
	$(PYTHON) ../tools/gen_paper_numbers.py

figures:
	$(PYTHON) ../doc/diagrams/gen_diagrams.py --pdf
	for plot in $(PLOTS); do $(PYTHON) figures/$$plot.py || exit 1; done

check: main.pdf
	$(PYTHON) ../tools/check_paper.py
	$(PYTHON) ../tools/gen_paper_numbers.py --check
	$(PYTHON) ../tools/check_bib.py --offline

# What arXiv needs and nothing else, compiled in an empty directory without BibTeX to
# prove that the archive is complete.
arxiv: arxiv.tar.gz
arxiv.tar.gz: main.pdf
	rm -rf arxiv.tmp && mkdir arxiv.tmp
	tar -cf - $(TEX) main.bbl references.bib $(FIGURES) | tar -xf - -C arxiv.tmp
	tar -czf $@ -C arxiv.tmp .
	cd arxiv.tmp && rm references.bib && for pass in 1 2 3; do \
		pdflatex -interaction=nonstopmode -halt-on-error main.tex > /dev/null || exit 1; done
	! grep -E "Warning: .*(undefined|Rerun)" arxiv.tmp/main.log
	rm -rf arxiv.tmp

clean:
	latexmk -C main.tex
	rm -rf arxiv.tmp arxiv.tar.gz main.bbl
