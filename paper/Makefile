# Build the PDF: make -C paper   (tables need uv; LaTeX needs pdflatex, bibtex, latexmk)
# MAIN_REF is the branch whose commit hash is printed in the data-availability section.
MAIN_REF ?= main
GEN := generated/candidates.tex generated/funnel_ns.tex generated/funnel_bh.tex generated/feros.tex generated/numbers.tex

all: ns_candidates.pdf

$(GEN): make_tables.py ../results/gaia_bh/gaia_ns_candidates.csv ../results/gaia_bh/gaia_bh_beyond_funnel.csv ../results/gaia_bh/gaia_ns_feros_rvs.csv ../results/gaia_bh/gaia_ns_rv_forecast_6687541573416724608.csv ../docs/spikes/gaia_ns_search.md
	cd .. && uv run python paper/make_tables.py

generated/build_info.tex: FORCE
	@mkdir -p generated
	@printf '%% written by paper/Makefile\n\\newcommand{\\maincommit}{%s}\n' "$$(git rev-parse $(MAIN_REF))" > $@.tmp
	@cmp -s $@.tmp $@ && rm $@.tmp || mv $@.tmp $@

generated/forecast.pdf: make_figures.py ../results/gaia_bh/gaia_ns_rv_forecast_6687541573416724608.csv
	cd .. && uv run python paper/make_figures.py

ns_candidates.pdf: ns_candidates.tex refs.bib $(GEN) generated/forecast.pdf generated/build_info.tex
	latexmk -pdf -interaction=nonstopmode -halt-on-error ns_candidates.tex
	latexmk -c ns_candidates.tex

refs: ## check refs.bib against Crossref and arXiv (network)
	cd .. && uv run python paper/verify_refs.py > paper/refs_check.log && grep -c '^\[' paper/refs_check.log

clean:
	latexmk -C ns_candidates.tex

FORCE:
.PHONY: all refs clean FORCE
