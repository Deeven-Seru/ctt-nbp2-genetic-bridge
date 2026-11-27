PYTHON ?= .venv/bin/python

.PHONY: help test coloc notebooks paper all

help:
	@echo "Targets: test, coloc, notebooks, paper, all"

test:
	PYTHONPATH=src $(PYTHON) -m unittest discover -s tests -v

coloc:
	PYTHONPATH=src $(PYTHON) -m cttnbp2.cli

notebooks:
	$(PYTHON) scripts/build_notebook.py
	$(PYTHON) scripts/build_external_notebook.py
	$(PYTHON) scripts/build_math_notebook.py
	$(PYTHON) -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=600 CTTNBP2_falsification_analysis.ipynb
	$(PYTHON) -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=600 CTTNBP2_external_validation.ipynb
	$(PYTHON) -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=600 CTTNBP2_mathematical_coloc.ipynb

paper:
	cd paper && tectonic paper.tex

all: test coloc notebooks paper
