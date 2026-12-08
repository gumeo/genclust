# Build the theory document and copy the PDF to inst/doc.
#
#   make          regenerate figures and build the PDF
#   make pdf      build the PDF from existing figures
#   make figures  regenerate figures only (requires genclust to be installed)
#
# Set LATEX to your LaTeX engine; tectonic and latexmk both work.
LATEX ?= latexmk -pdf -interaction=nonstopmode
DOC = genclust_theory

all: figures pdf

figures:
	Rscript ../inst/scripts/scale_invariance.R figures
	Rscript ../inst/scripts/local_optima.R figures

pdf:
	$(LATEX) $(DOC).tex
	cp $(DOC).pdf ../inst/doc/$(DOC).pdf

clean:
	rm -f $(DOC).aux $(DOC).log $(DOC).out $(DOC).fls $(DOC).fdb_latexmk $(DOC).pdf

.PHONY: all figures pdf clean
