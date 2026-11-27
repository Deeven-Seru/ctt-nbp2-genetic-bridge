"""CTTNBP2 genetic-architecture analysis package.

Public API
----------
``coloc``
    Canonical approximate-Bayes-factor colocalization engine.
``io``
    Readers for the raw GWAS and GTEx inputs used in this project.
``cli``
    Command-line entry point that reproduces the reported colocalization table.
"""

from .coloc import ColocResult, abf, coloc_abf, prepare, prior_sensitivity
from .io import load_locus_data

__version__ = "0.1.0"

__all__ = [
    "ColocResult",
    "abf",
    "coloc_abf",
    "prepare",
    "prior_sensitivity",
    "load_locus_data",
    "__version__",
]
