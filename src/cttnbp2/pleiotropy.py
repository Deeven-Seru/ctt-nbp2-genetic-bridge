"""Confound-audited cross-disease pleiotropy scoring.

Open Targets gene-disease scores are heavily influenced by research attention.
This module provides a small, reusable procedure for asking whether a nominated
cross-disease gene is an artifact of that attention:

1. Residualise each disease's genetic-association score on its literature score
   across genes.
2. Score genes by the product of their (optionally residualised) genetic scores
   in two diseases.
3. Calibrate the observed score against a permutation null that destroys the
   gene-level coupling between the two diseases.

The procedure is deliberately simple and auditable.  It is a control, not a
new predictor: its purpose is to survive or kill a pleiotropy nomination.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .attention import EvidenceTensor


@dataclass
class PairScore:
    """Result of a two-disease pleiotropy audit."""

    disease_a: str
    disease_b: str
    n_genes: int
    method: str  # "raw" or "literature_debiased"
    gene_scores: dict[str, float]
    gene_rank: int
    gene_percentile: float
    empirical_p: float
    null_max_mean: float
    null_max_q95: float


def residualize(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Return residuals of y after least-squares regression on x.

    Genes where x <= 0 are kept but assigned the fitted intercept-only value,
    so their residual is y - mean(y among x > 0).
    """

    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    usable = x > 0
    if usable.sum() < 10 or np.std(x[usable]) == 0:
        return y - y.mean()
    slope = float(np.cov(x[usable], y[usable], bias=True)[0, 1] / np.var(x[usable]))
    intercept = float(y[usable].mean() - slope * x[usable].mean())
    return y - (intercept + slope * x)


def disease_scores(
    tensor: EvidenceTensor, disease: str, debias: bool
) -> np.ndarray:
    """Genetic scores for one disease, optionally literature-residualised."""

    d = tensor.diseases.index(disease)
    g = tensor.feature_index["genetic_association"]
    scores = tensor.values[:, d, g].astype(float).copy()
    if debias:
        lit = tensor.values[:, d, tensor.feature_index["literature"]].astype(float)
        scores = residualize(scores, lit)
    return scores


def audit_pair(
    tensor: EvidenceTensor,
    disease_a: str,
    disease_b: str,
    gene: str,
    debias: bool = False,
    n_permutations: int = 10000,
    seed: int = 17,
) -> PairScore:
    """Rank one gene on a two-disease product score with a permutation null."""

    da = tensor.diseases.index(disease_a)
    db = tensor.diseases.index(disease_b)
    observed = tensor.observed[:, da] & tensor.observed[:, db]
    raw_a = tensor.values[:, da, tensor.feature_index["genetic_association"]]
    raw_b = tensor.values[:, db, tensor.feature_index["genetic_association"]]
    valid = observed & (raw_a > 0) & (raw_b > 0)

    a = disease_scores(tensor, disease_a, debias)[valid]
    b = disease_scores(tensor, disease_b, debias)[valid]
    genes = [g for g, keep in zip(tensor.genes, valid) if keep]
    scores = np.clip(a, 0, None) * np.clip(b, 0, None)

    pos = genes.index(gene)
    observed_score = float(scores[pos])
    rank = int((scores > observed_score).sum()) + 1
    percentile = float((scores <= observed_score).mean() * 100)

    # Permutation null: shuffle one disease's scores across genes. This breaks
    # the gene-level coupling while preserving both marginal score distributions.
    rng = np.random.default_rng(seed)
    null_max = np.empty(n_permutations, dtype=float)
    for i in range(n_permutations):
        shuffled = rng.permutation(b)
        null_max[i] = float((np.clip(a, 0, None) * np.clip(shuffled, 0, None)).max())
    empirical_p = float((null_max >= observed_score).mean())

    return PairScore(
        disease_a=disease_a,
        disease_b=disease_b,
        n_genes=int(valid.sum()),
        method="literature_debiased" if debias else "raw",
        gene_scores={gene: observed_score},
        gene_rank=rank,
        gene_percentile=percentile,
        empirical_p=empirical_p,
        null_max_mean=float(null_max.mean()),
        null_max_q95=float(np.quantile(null_max, 0.95)),
    )
