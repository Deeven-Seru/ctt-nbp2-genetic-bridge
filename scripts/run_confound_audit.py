"""Audit the CTTNBP2 cross-disease nomination for research-attention bias."""

from __future__ import annotations

import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cttnbp2.attention import build_evidence_tensor  # noqa: E402
from cttnbp2.pleiotropy import audit_pair, disease_scores  # noqa: E402

OUT = ROOT / "results" / "attention"
OUT.mkdir(parents=True, exist_ok=True)

tensor = build_evidence_tensor(ROOT / "data")
gene = "CTTNBP2"
d1, d2 = "type 2 diabetes mellitus", "major depressive disorder"

primary = {}
for debias in (False, True):
    result = audit_pair(tensor, d1, d2, gene, debias=debias, n_permutations=10000, seed=17)
    primary["literature_debiased" if debias else "raw"] = {
        "n_genes": result.n_genes,
        "score": result.gene_scores[gene],
        "rank": result.gene_rank,
        "percentile": result.gene_percentile,
        "empirical_p": result.empirical_p,
        "null_max_mean": result.null_max_mean,
        "null_max_q95": result.null_max_q95,
    }
    print(f"{result.method:20s} score={result.gene_scores[gene]:.4f} rank={result.gene_rank}/{result.n_genes} "
          f"perm_p={result.empirical_p:.4f} null_max_q95={result.null_max_q95:.4f}")

# How exceptional is CTTNBP2 across every disease pair, not just the chosen one?
pair_ranks = []
for a, b in combinations(tensor.diseases, 2):
    da, db = tensor.diseases.index(a), tensor.diseases.index(b)
    raw = disease_scores(tensor, a, debias=False)
    raw_b = disease_scores(tensor, b, debias=False)
    deb = disease_scores(tensor, b, debias=True)
    deb_a = disease_scores(tensor, a, debias=True)
    # Validity comes from raw observed genetics; residual scores may be negative.
    valid = tensor.observed[:, da] & tensor.observed[:, db] & (raw > 0) & (raw_b > 0)
    if valid.sum() < 30 or not valid[tensor.gene_index[gene]]:
        continue
    idx = tensor.gene_index[gene]
    score_raw = float(np.clip(raw[idx], 0, None) * np.clip(raw_b[idx], 0, None))
    score_deb = float(np.clip(deb_a[idx], 0, None) * np.clip(deb[idx], 0, None))
    pr_raw = float((np.clip(raw[valid], 0, None) * np.clip(raw_b[valid], 0, None) <= score_raw).mean() * 100)
    pr_deb = float((np.clip(deb_a[valid], 0, None) * np.clip(deb[valid], 0, None) <= score_deb).mean() * 100)
    pair_ranks.append({"a": a, "b": b, "n": int(valid.sum()), "raw_percentile": pr_raw, "debiased_percentile": pr_deb})

ranks_raw = np.array([p["raw_percentile"] for p in pair_ranks])
ranks_deb = np.array([p["debiased_percentile"] for p in pair_ranks])
print(f"\nCTTNBP2 across {len(pair_ranks)} evaluable disease pairs:")
print(f"  raw percentile      mean={ranks_raw.mean():.1f}  pairs>=99th={(ranks_raw>=99).sum()}")
print(f"  debiased percentile mean={ranks_deb.mean():.1f}  pairs>=99th={(ranks_deb>=99).sum()}")

lit_genetic = []
for disease in tensor.diseases:
    d = tensor.diseases.index(disease)
    g = tensor.feature_index["genetic_association"]
    l = tensor.feature_index["literature"]
    obs = tensor.observed[:, d]
    x, y = tensor.values[obs, d, l], tensor.values[obs, d, g]
    rho = float(spearmanr(x, y).statistic) if len(x) > 10 and np.std(x) > 0 and np.std(y) > 0 else None
    lit_genetic.append({"disease": disease, "n": int(obs.sum()), "spearman_literature_genetic": rho})

payload = {
    "gene": gene,
    "primary_pair": primary,
    "all_pairs": pair_ranks,
    "summary": {
        "n_pairs": len(pair_ranks),
        "mean_raw_percentile": float(ranks_raw.mean()),
        "mean_debiased_percentile": float(ranks_deb.mean()),
        "pairs_raw_ge_99": int((ranks_raw >= 99).sum()),
        "pairs_debiased_ge_99": int((ranks_deb >= 99).sum()),
    },
    "literature_genetic_correlation": lit_genetic,
}
(OUT / "confound_audit.json").write_text(json.dumps(payload, indent=2))
print(f"\nWrote {OUT / 'confound_audit.json'}")
