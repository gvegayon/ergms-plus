# Renders the "behaviors as nodes" example. `make` renders all four parts;
# `make part1` (or part2, part3, part4) renders one. A part is re-rendered
# only when its source, helper.R, or _macros.qmd changed.

SHARED = helper.R _macros.qmd

.PHONY: all part1 part2 part3 part4 clean-fits

all: part1 part2 part3 part4

part1: part1.md
part2: part2.md
part3: part3.md
part4: part4.md

part1.md: part1.qmd $(SHARED)
	quarto render $<

part2.md: part2.qmd $(SHARED)
	quarto render $<

# Part 3 loads the fits of parts 1 and 2 from results/.
part3.md: part3.qmd $(SHARED) part1.md part2.md
	quarto render $<

# Part 4 loads the fit of part 1 from results/.
part4.md: part4.qmd $(SHARED) part1.md
	quarto render $<

# Deletes the cached model fits so the next render refits them.
clean-fits:
	rm -rf results
