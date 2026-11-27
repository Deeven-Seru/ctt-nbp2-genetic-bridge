"""Readers for the public summary-statistic inputs used in this project."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd


def read_t2d_region(path: str | Path) -> pd.DataFrame:
    """Read the whitespace-delimited DIAGRAM GCST006867 locus extract."""

    return pd.read_csv(path, sep=r"\s+")


def read_mdd_region(path: str | Path) -> pd.DataFrame:
    """Read the tab-delimited, harmonised GCST005902 locus extract."""

    return pd.read_csv(path, sep="\t")


def read_gtex_eqtl(path: str | Path) -> pd.DataFrame:
    """Read a GTEx v8 single-tissue eQTL JSON export."""

    with open(path, encoding="utf-8") as handle:
        return pd.DataFrame(json.load(handle))


def load_locus_data(data_dir: str | Path = "data") -> dict[str, Any]:
    """Load all four raw locus-level inputs from a data directory."""

    root = Path(data_dir)
    return {
        "t2d": read_t2d_region(root / "T2D_locus_region.tsv"),
        "mdd": read_mdd_region(root / "MDD_GCST005902_region.tsv"),
        "gtex_adipose": read_gtex_eqtl(root / "gtex_Adipose_Subcutaneous_CTTNBP2_eqtls.json"),
        "gtex_fibroblast": read_gtex_eqtl(root / "gtex_fibroblast_CTTNBP2_eqtls.json"),
    }
