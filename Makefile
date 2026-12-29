export SOURCE_DATE_EPOCH = 1798502400
export FORCE_SOURCE_DATE = 1
export TZ = UTC
PYTHON ?= python3
PDFLATEX ?= pdflatex
TEXFLAGS = -interaction=nonstopmode -halt-on-error -file-line-error

.PHONY: all verify paper integrity

all: verify paper

integrity:
	sha256sum -c SHA256SUMS

verify:
	$(PYTHON) -B run_checks.py

paper:
	cd paper && $(PDFLATEX) $(TEXFLAGS) main.tex
	cd paper && $(PDFLATEX) $(TEXFLAGS) main.tex
	cd paper && $(PDFLATEX) $(TEXFLAGS) main.tex
	! grep -E 'LaTeX Warning|Package .* Warning|Overfull|Underfull|Missing character' paper/main.log
