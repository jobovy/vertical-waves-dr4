MS = ms
PDF = vertical-wave-solar-neighborhood-gaia-dr4.pdf
LATEX ?= pdflatex -interaction=nonstopmode -halt-on-error
BIBTEX ?= bibtex

all: $(PDF)

$(PDF): $(MS).pdf
	cp $(MS).pdf $(PDF)

$(MS).pdf: $(MS).tex body.tex backmatter.tex refs.bib $(wildcard figures/*.pdf)
	$(LATEX) $(MS).tex
	$(BIBTEX) $(MS)
	$(LATEX) $(MS).tex
	$(LATEX) $(MS).tex

figures:
	cd figures && python make_figures.py

check:
	@echo "overfull boxes: $$(grep -a -c 'Overfull' $(MS).log || true)"
	@grep -a "Citation .* undefined\|Reference .* undefined\|multiply defined" $(MS).log || echo "no undefined citations or references"

clean:
	rm -f $(MS).aux $(MS).bbl $(MS).blg $(MS).log $(MS).out $(MS).pdf

.PHONY: all figures check clean
