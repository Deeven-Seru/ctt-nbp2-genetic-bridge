"""Benchmark self-supervised cross-disease attention against honest baselines.

Task: for a held-out gene, predict its genetic-association score in a target
disease from genetic-association scores in the other 17 diseases.  CTTNBP2 is
forced into the held-out set so the method is evaluated zero-shot on the gene
this project previously nominated.

Baselines span the obvious explanations: global mean, the single best source
disease (an optimistic single-source ceiling), correlation-weighted
co-association, ridge regression on all source diseases, and a truncated-SVD
low-rank model.  Every method is also run on literature-de-biased residuals to
test whether apparent pleiotropy is just research attention.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.decomposition import TruncatedSVD

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cttnbp2.attention import (  # noqa: E402
    build_evidence_tensor,
    mask_and_predict,
    train_transfer_model,
)

OUT = ROOT / "results" / "attention"
OUT.mkdir(parents=True, exist_ok=True)
torch.set_num_threads(4)

SEEDS = (7, 19, 31)
TEST_FRACTION = 0.20
GENE_OF_INTEREST = "CTTNBP2"


def finite_rho(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 5 or np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(spearmanr(a, b).statistic)


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)) and not np.isfinite(float(obj)):
        return None
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    return obj


def debias(train_x: np.ndarray, train_y: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Fit y = a + b*x on genes where x is nonzero; return residuals and coefs."""
    usable = train_x > 0
    if usable.sum() < 10 or np.std(train_x[usable]) == 0:
        return train_y - train_y.mean(), float(train_y.mean()), 0.0
    x = train_x[usable]
    y = train_y[usable]
    b = float(np.cov(x, y, bias=True)[0, 1] / np.var(x))
    a = float(y.mean() - b * x.mean())
    return train_y - (a + b * train_x), a, b


def evaluate_disease(
    tensor,
    train_idx: np.ndarray,
    test_idx: np.ndarray,
    target_name: str,
    source_names: list[str],
    x_train: np.ndarray,
    x_test: np.ndarray,
    y_train: np.ndarray,
    y_test: np.ndarray,
    attention_preds: dict[int, np.ndarray] | None,
    eval_mask_override: np.ndarray | None = None,
    train_mask_override: np.ndarray | None = None,
) -> dict[str, object]:
    """Run all baselines plus attention for one target disease."""

    target = tensor.diseases.index(target_name)
    source_cols = [tensor.diseases.index(name) for name in source_names]
    lit = tensor.feature_index["literature"]

    # Evaluation mask: genes with a positive, observed truth in the target.
    # For de-biased scores the residual can be negative, so callers may pass
    # the mask derived from the raw genetic score explicitly.
    truth_obs = tensor.observed[test_idx, target]
    eval_mask = truth_obs & (y_test > 0) if eval_mask_override is None else eval_mask_override
    train_mask = (
        tensor.observed[train_idx, target] & (y_train > 0)
        if train_mask_override is None
        else train_mask_override
    )
    if eval_mask.sum() < 5 or train_mask.sum() < 20:
        return {"target": target_name, "n_evaluated": int(eval_mask.sum()), "status": "insufficient data"}

    y_true = y_test[eval_mask]
    gene_row = tensor.gene_index[GENE_OF_INTEREST]
    gene_pos = int(np.where(test_idx == gene_row)[0][0])

    preds: dict[str, np.ndarray] = {}

    # 1. Global mean.
    preds["global_mean"] = np.full(len(test_idx), float(y_train[train_mask].mean()))

    # 2. Single-source ceiling (oracle: best source by train correlation).
    source_rhos: list[tuple[float, str, np.ndarray]] = []
    for j, name in enumerate(source_names):
        row = x_train[:, j]
        source_d = tensor.diseases.index(name)
        value_ok = tensor.observed[train_idx, source_d] & (
            (row > 0) if attention_preds is not None else np.isfinite(row)
        )
        m = train_mask & value_ok
        if m.sum() > 20:
            rho = finite_rho(row[m], y_train[m])
            if np.isfinite(rho):
                source_rhos.append((rho, name, x_test[:, j]))
    if source_rhos:
        best_rho, best_source, best_vec = max(source_rhos, key=lambda t: t[0])
        preds["best_single_source"] = best_vec
    else:
        best_rho, best_source = float("nan"), ""

    # 3. Correlation-weighted co-association (nonnegative weights).
    weights = np.array([max(0.0, r) for r, _, _ in source_rhos])
    if weights.sum() > 0:
        vectors = np.array([v for _, _, v in source_rhos])
        preds["coassociation"] = (vectors * weights[:, None]).sum(axis=0) / weights.sum()
    else:
        preds["coassociation"] = preds["global_mean"]

    # 4. Ridge on all source genetic scores.
    ridge_fit_mask = train_mask & np.isfinite(x_train).all(axis=1)
    ridge = Ridge(alpha=10.0).fit(x_train[ridge_fit_mask], y_train[ridge_fit_mask])
    preds["ridge"] = ridge.predict(x_test)

    # 5. Truncated SVD low-rank reconstruction + ridge readout.
    n_components = min(5, x_train.shape[1] - 1)
    svd = TruncatedSVD(n_components=n_components, random_state=0)
    z_train = svd.fit_transform(x_train)
    z_test = svd.transform(x_test)
    svd_model = Ridge(alpha=10.0).fit(z_train[ridge_fit_mask], y_train[ridge_fit_mask])
    preds["svd_lowrank"] = svd_model.predict(z_test)

    # 6. Attention: average over seeds (raw-mode only).
    if attention_preds is not None:
        attn_stack = np.array([attention_preds[seed][target_name] for seed in SEEDS])
        preds["attention"] = attn_stack.mean(axis=0)

    # 7. Literature-only confound probe: target literature score, normally
    #    unavailable when masked, included to quantify how much biology is
    #    just research attention.
    lit_vec = tensor.values[test_idx, target, lit].astype(float)
    preds["literature_proxy"] = lit_vec

    result: dict[str, object] = {
        "target": target_name,
        "status": "ok",
        "n_evaluated": int(eval_mask.sum()),
        "n_train": int(train_mask.sum()),
        "best_source": best_source,
        "best_source_train_rho": float(best_rho),
        "methods": {},
    }

    for method, vector in preds.items():
        result["methods"][method] = {  # type: ignore[index]
            "spearman": finite_rho(vector[eval_mask], y_true),
            "rmse": float(np.sqrt(np.mean((vector[eval_mask] - y_true) ** 2))),
            "cttbp2_prediction": float(vector[gene_pos]),
            "cttbp2_percentile": float((vector[eval_mask] <= vector[gene_pos]).mean() * 100),
        }
    result["cttbp2_true"] = float(y_test[gene_pos])  # type: ignore[index]
    return result


def main() -> None:
    print("Building evidence tensor...")
    tensor = build_evidence_tensor(ROOT / "data")
    genetic = tensor.feature_index["genetic_association"]
    lit = tensor.feature_index["literature"]
    print(f"  genes={len(tensor.genes)} diseases={len(tensor.diseases)}")

    rng = np.random.default_rng(11)
    perm = rng.permutation(len(tensor.genes))
    n_test = int(TEST_FRACTION * len(perm))
    test_idx = perm[:n_test]
    train_idx = perm[n_test:]
    gene_row = tensor.gene_index[GENE_OF_INTEREST]
    train_idx = train_idx[train_idx != gene_row]
    if gene_row not in set(test_idx):
        test_idx = np.concatenate([test_idx, [gene_row]])
    print(f"  train={len(train_idx)} test={len(test_idx)} ({GENE_OF_INTEREST} held out)")

    print("Training attention models...")
    attention_preds: dict[int, dict[str, np.ndarray]] = {}
    loss_curves: dict[int, list[float]] = {}
    for seed in SEEDS:
        model, losses = train_transfer_model(
            tensor, train_idx, epochs=80, batch_size=256, lr=3e-3, seed=seed
        )
        loss_curves[seed] = losses
        attention_preds[seed] = {
            name: mask_and_predict(model, tensor, test_idx, name)[:, genetic]
            for name in tensor.diseases
        }
        print(f"  seed={seed} final_loss={losses[-1]:.4f}")

    raw_genetic = tensor.values[:, :, genetic]
    results = []
    for target_name in tensor.diseases:
        target = tensor.diseases.index(target_name)
        source_names = [n for i, n in enumerate(tensor.diseases) if i != target]
        source_cols = [tensor.diseases.index(n) for n in source_names]

        # Raw scores.
        raw = evaluate_disease(
            tensor, train_idx, test_idx, target_name, source_names,
            raw_genetic[train_idx][:, source_cols],
            raw_genetic[test_idx][:, source_cols],
            raw_genetic[train_idx, target],
            raw_genetic[test_idx, target],
            {s: attention_preds[s] for s in SEEDS},
        )

        # Literature-de-biased scores: regress genetic on literature per disease.
        deb = {"mode": "literature_debiased", "methods": {}, "status": "ok"}
        deb_train = np.empty_like(raw_genetic[train_idx])
        deb_test = np.empty_like(raw_genetic[test_idx])
        for d in range(len(tensor.diseases)):
            resid_train, a, b = debias(
                tensor.values[train_idx, d, lit].astype(float),
                raw_genetic[train_idx, d],
            )
            deb_train[:, d] = resid_train
            deb_test[:, d] = raw_genetic[test_idx, d] - (a + b * tensor.values[test_idx, d, lit].astype(float))

        raw_eval_mask = tensor.observed[test_idx, target] & (raw_genetic[test_idx, target] > 0)
        raw_train_mask = tensor.observed[train_idx, target] & (raw_genetic[train_idx, target] > 0)
        deb_result = evaluate_disease(
            tensor, train_idx, test_idx, target_name, source_names,
            deb_train[:, source_cols], deb_test[:, source_cols],
            deb_train[:, target], deb_test[:, target],
            None, raw_eval_mask, raw_train_mask,
        )
        deb["methods"] = {
            name: vals
            for name, vals in deb_result.get("methods", {}).items()
            if name != "literature_proxy"
        }
        results.append({"target": target_name, "raw": raw, "debiased": deb})

    # Aggregate: mean Spearman over evaluable targets, and win counts.
    methods = ["global_mean", "best_single_source", "coassociation", "ridge", "svd_lowrank", "attention", "literature_proxy"]
    summary: dict[str, dict[str, float | int]] = {}
    for mode in ("raw", "debiased"):
        for method in methods:
            rhos = [
                r[mode]["methods"][method]["spearman"]
                for r in results
                if r[mode].get("status") == "ok"
                and method in r[mode]["methods"]
                and r[mode]["methods"][method]["spearman"] is not None
            ]
            rhos = [float(x) for x in rhos if np.isfinite(float(x))]
            if rhos:
                summary[f"{mode}__{method}"] = {
                    "mean_spearman": float(np.mean(rhos)),
                    "median_spearman": float(np.median(rhos)),
                    "n_targets": len(rhos),
                }

    evaluable = [r for r in results if r["raw"].get("status") == "ok"]
    for method in methods:
        wins = 0
        for r in evaluable:
            vals = {}
            for m in methods[:-1]:
                v = r["raw"]["methods"][m]["spearman"]
                vals[m] = float(v) if v is not None else float("-inf")
            if method == "literature_proxy":
                continue
            if vals.get(method, float("-inf")) >= max(vals.values()):
                wins += 1
        summary[f"raw__{method}__wins"] = wins

    payload = {
        "task": "leave-one-disease-out genetic-score prediction",
        "n_genes": len(tensor.genes),
        "n_train": int(len(train_idx)),
        "n_test": int(len(test_idx)),
        "seeds": list(SEEDS),
        "gene_of_interest": GENE_OF_INTEREST,
        "final_losses": {str(s): float(loss_curves[s][-1]) for s in SEEDS},
        "summary": summary,
        "results": results,
    }
    (OUT / "benchmark_results.json").write_text(json.dumps(clean(payload), indent=2))

    print("\n=== Aggregate (raw evidence) ===")
    for method in methods:
        key = f"raw__{method}"
        if key in summary:
            s = summary[key]
            print(f"  {method:22s} mean rho={s['mean_spearman']:+.3f}  median={s['median_spearman']:+.3f}  n={s['n_targets']}")

    print("\n=== Aggregate (literature-debiased) ===")
    for method in methods:
        key = f"debiased__{method}"
        if key in summary:
            s = summary[key]
            print(f"  {method:22s} mean rho={s['mean_spearman']:+.3f}  median={s['median_spearman']:+.3f}  n={s['n_targets']}")

    print(f"\nFull results: {OUT / 'benchmark_results.json'}")


if __name__ == "__main__":
    main()
