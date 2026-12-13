# Renders the "behaviors as nodes" example. `make` renders all four parts and
# the README; `make part1` (or part2, part3, part4, readme) renders one. A
# document is re-rendered only when its source, helper.R, or _macros.qmd
# changed. `make pdf` combines the rendered parts into a single PDF.
# `make figures` redraws the SVG figures of the F() and Sum() terms.
# `make slides` renders the short presentation (index.qmd) to index.html.

SHARED = helper.R _macros.qmd
PARTS  = part1.md part2.md part3.md part4.md
PDF    = behaviors-as-nodes.pdf

# LaTeX engine for the PDF. Falls back to TinyTeX (installed by Quarto or the
# tinytex R package) when xelatex is not on the PATH. Override with
# `make pdf PDF_ENGINE=/path/to/xelatex`.
PDF_ENGINE ?= $(shell command -v xelatex || \
  echo $(HOME)/Library/TinyTeX/bin/universal-darwin/xelatex)

.PHONY: all figures part1 part2 part3 part4 readme slides pdf clean-fits

all: part1 part2 part3 part4 readme

FIGURES = figures/cooccurrence-directed.svg figures/cooccurrence.svg figures/exposure.svg figures/nonmatch.svg

figures: $(FIGURES)

$(FIGURES): figures/make-figures.R
	Rscript $<

SLIDE_FIGURES = figures/slides-attributes.svg figures/slides-nodes.svg

$(SLIDE_FIGURES): figures/make-slide-figures.R
	Rscript $<

# The slides show the fits of parts 1-3 (results/fit*.rds).
slides: index.html

index.html: index.qmd style.scss $(SHARED) part1.md part2.md part3.md $(SLIDE_FIGURES) \
  figures/parts-of-ergm.svg figures/exposure.svg
	quarto render $<

part1: part1.md
part2: part2.md
part3: part3.md
part4: part4.md
readme: README.md

part1.md: part1.qmd $(SHARED) figures/cooccurrence-directed.svg
	quarto render $<

part2.md: part2.qmd $(SHARED) figures/exposure.svg figures/cooccurrence.svg
	quarto render $<

# Part 3 loads the fits of parts 1 and 2 from results/.
part3.md: part3.qmd $(SHARED) part1.md part2.md figures/nonmatch.svg
	quarto render $<

# Part 4 loads the fit of part 1 from results/.
part4.md: part4.qmd $(SHARED) part1.md
	quarto render $<

# The README tabulates the fits of parts 1-3 from results/.
README.md: README.qmd $(SHARED) part1.md part2.md part3.md
	quarto render $<

# Combines the four parts into one PDF. --file-scope parses each part on its
# own, so footnotes and section names repeated across parts do not clash, and
# links between parts become links within the PDF. Pandoc has no target for a
# link to a whole part (e.g., `part1.md`), so a temporary copy of each part
# points those links to its first section (`part1.md#idea`).
PDF_TMP = .pdf-build

pdf: $(PDF)

$(PDF): $(PARTS)
	rm -rf $(PDF_TMP) && mkdir $(PDF_TMP)
	for f in $(PARTS); do \
	  sed -E 's/\]\((part[0-9]+\.md)\)/](\1#idea)/g' $$f > $(PDF_TMP)/$$f; \
	done
	cd $(PDF_TMP) && pandoc $(PARTS) \
	  --file-scope \
	  --resource-path=.. \
	  --toc \
	  --pdf-engine="$(PDF_ENGINE)" \
	  --metadata title="Behaviors as nodes" \
	  --metadata author="George G. Vega Yon" \
	  --variable geometry:margin=1in \
	  --variable linkcolor=blue \
	  --output ../$@
	rm -rf $(PDF_TMP)

# Deletes the cached model fits so the next render refits them.
clean-fits:
	rm -rf results
