"""Canonical approximate-Bayes-factor colocalization.

This module implements the colocalization model of Giambartolomei et al.
(2014) as used by the ``coloc`` R package (``combine.abf``).  Given per-variant
effect estimates and standard errors for two traits, it computes posterior
probabilities for five mutually exclusive hypotheses:

* H0 -- neither trait has a causal variant in the region
* H1 -- trait 1 has a causal variant, trait 2 does not
* H2 -- trait 2 has a causal variant, trait 1 does not
* H3 -- both traits have causal variants, and they are *different*
* H4 -- both traits have causal variants, and they are the *same*

The decision threshold used throughout the project is PPH4 > 0.8.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping

import numpy as np
import pandas as pd
from scipy.stats import norm

DEFAULT_P1 = 1e-4
DEFAULT_P2 = 1e-4
DEFAULT_P12 = 1e-5
DEFAULT_V = 0.15
DEFAULT_PRIOR_VARIANCES = (0.05, 0.15, 0.30, 0.50)


@dataclass(frozen=True)
class ColocResult:
    """Posterior probabilities and the number of shared variants tested."""

    posteriors: Mapping[str, float]
    n_variants: int

    @property
    def pph4(self) -> float:
        """Posterior probability of a single shared causal variant."""
        return float(self.posteriors["H4"])

    @property
    def pph3(self) -> float:
        """Posterior probability of two distinct causal variants."""
        return float(self.posteriors["H3"])

    def verdict(self, threshold: float = 0.8) -> str:
        """Return the colocalization call at a given PPH4 threshold."""
        return "COLOCALIZED" if self.pph4 > threshold else "NOT colocalized"


def prepare(
    df: pd.DataFrame,
    rs_col: str,
    beta_col: str,
    se_col: str | None = None,
    p_col: str | None = None,
) -> pd.DataFrame:
    """Return a standardized frame indexed by rsID with ``beta`` and ``se``.

    When a standard-error column is absent, ``se`` is reconstructed from the
    two-sided z-score implied by the p-value: ``se = |beta| / z``, where
    ``z = norm.isf(p / 2)``.  Non-finite, zero-standard-error, and duplicate
    rsID rows are removed.
    """

    if se_col is None and p_col is None:
        raise ValueError("provide either se_col or p_col")

    cols = [rs_col, beta_col] + ([se_col] if se_col else []) + ([p_col] if p_col else [])
    names = ["rsid", "beta"] + (["se"] if se_col else []) + (["p"] if p_col else [])
    out = df[cols].copy()
    out.columns = names
    out = out.dropna()

    if "se" not in out.columns:
        out = out[out["p"] > 0]
        out["se"] = np.abs(out["beta"]) / norm.isf(out["p"] / 2)

    out = out[(out["se"] > 0) & np.isfinite(out["se"]) & np.isfinite(out["beta"])]
    return out.drop_duplicates("rsid").set_index("rsid")


def abf(beta: np.ndarray | float, se: np.ndarray | float, V: float = DEFAULT_V) -> np.ndarray | float:
    """Approximate Bayes factor for a single variant or an array of variants."""

    beta_arr = np.asarray(beta, dtype=float)
    se_arr = np.asarray(se, dtype=float)
    if np.any(se_arr <= 0):
        raise ValueError("standard errors must be positive")
    # Canonical coloc: r = sd_prior^2 / (sd_prior^2 + var(beta));
    # ABF = sqrt(1-r) * exp(0.5 * r * z^2), z = beta / se.
    r = V / (V + se_arr**2)
    z = beta_arr / se_arr
    value = np.sqrt(1.0 - r) * np.exp(0.5 * r * z**2)
    return value if value.ndim else float(value)


def coloc_abf(
    trait1: pd.DataFrame,
    trait2: pd.DataFrame,
    p1: float = DEFAULT_P1,
    p2: float = DEFAULT_P2,
    p12: float = DEFAULT_P12,
    V: float = DEFAULT_V,
) -> ColocResult:
    """Run colocalization over rsIDs shared by two standardized frames."""

    common = sorted(set(trait1.index) & set(trait2.index))
    if not common:
        raise ValueError("no shared rsIDs between the two traits")

    a = trait1.loc[common]
    b = trait2.loc[common]
    ab1 = np.asarray(abf(a["beta"].to_numpy(), a["se"].to_numpy(), V))
    ab2 = np.asarray(abf(b["beta"].to_numpy(), b["se"].to_numpy(), V))

    s1 = float(ab1.sum())
    s2 = float(ab2.sum())
    s12 = float((ab1 * ab2).sum())

    # Canonical combine.abf (chr1swallace/coloc):
    #   logPP3 = log(p1) + log(p2) + logdiff(logsum(l1)+logsum(l2), logsum(l1+l2))
    #   logPP4 = log(p12) + logsum(l1+l2)
    h3_term = p1 * p2 * (s1 * s2 - s12)
    h4_term = p12 * s12
    z = 1.0 + p1 * s1 + p2 * s2 + h3_term + h4_term

    posteriors = {
        "H0": 1.0 / z,
        "H1": p1 * s1 / z,
        "H2": p2 * s2 / z,
        "H3": h3_term / z,
        "H4": h4_term / z,
    }
    return ColocResult(posteriors=posteriors, n_variants=len(common))


def prior_sensitivity(
    trait1: pd.DataFrame,
    trait2: pd.DataFrame,
    variances: Iterable[float] = DEFAULT_PRIOR_VARIANCES,
    **kwargs: float,
) -> dict[float, float]:
    """Return PPH4 across a grid of prior effect-variance values."""

    return {
        float(V): coloc_abf(trait1, trait2, V=float(V), **kwargs).pph4
        for V in variances
    }
