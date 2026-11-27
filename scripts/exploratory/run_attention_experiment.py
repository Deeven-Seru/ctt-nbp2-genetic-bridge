"""Run the self-supervised pleiotropy-attention experiment."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cttnbp2.attention import (  # noqa: E402
    attention_matrix,
    build_evidence_tensor,
    evaluate_target,
    mask_and_predict,
    train_model,
)

OUT = ROOT / "results" / "attention"
OUT.mkdir(parents=True, exist_ok=True)
torch.set_num_threads(4)

print("Building evidence tensor...")
tensor = build_evidence_tensor(ROOT / "data")
print(f"  genes={len(tensor.genes)} diseases={len(tensor.diseases)} features=10")

rng = np.random.default_rng(11)
perm = rng.permutation(len(tensor.genes))
n_test = int(0.20 * len(perm))
test_idx = perm[:n_test]
train_idx = perm[n_test:]

gene_row = tensor.gene_index["CTTNBP2"]
train_idx = train_idx[train_idx != gene_row]
if gene_row not in set(test_idx):
    test_idx = np.concatenate([test_idx, [gene_row]])
print(f"  train genes={len(train_idx)} test genes={len(test_idx)} (CTTNBP2 held out)")

print("Pretraining masked-disease attention model...")
model, losses = train_model(
    tensor, train_idx, epochs=80, batch_size=256, lr=3e-3, mask_prob=0.25
)
print(f"  final loss={losses[-1]:.4f}")

results = [evaluate_target(model, tensor, test_idx, disease) for disease in tensor.diseases]
rho_model_all = np.array([r["spearman_model"] for r in results])
rho_base_all = np.array([r["spearman_best_single_source"] for r in results])
valid = np.isfinite(rho_model_all) & np.isfinite(rho_base_all)
rho_model = rho_model_all[valid]
rho_base = rho_base_all[valid]
wins = int((rho_model > rho_base).sum())

def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(v) for v in obj]
    if isinstance(obj, float) and not np.isfinite(obj):
        return None
    return obj

payload = {
    "n_genes": len(tensor.genes),
    "n_diseases": len(tensor.diseases),
    "n_train": int(len(train_idx)),
    "n_test": int(len(test_idx)),
    "final_loss": float(losses[-1]),
    "losses": [float(x) for x in losses[::40]],
    "mean_spearman_model": float(rho_model.mean()),
    "mean_spearman_best_single_source": float(rho_base.mean()),
    "targets_won": wins,
    "targets_total": len(results),
    "evaluations": results,
}
(OUT / "attention_results.json").write_text(json.dumps(clean(payload), indent=2))

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(losses, lw=1, alpha=0.6)
ax.set_xlabel("Optimizer step")
ax.set_ylabel("Masked-evidence MSE")
ax.set_title("Self-supervised pretraining")
fig.tight_layout()
fig.savefig(OUT / "training_loss.png", dpi=180)
plt.close(fig)

target = "major depressive disorder"
target_d = tensor.diseases.index(target)
genetic = tensor.feature_index["genetic_association"]
truth = tensor.values[test_idx, target_d, genetic]
pred = mask_and_predict(model, tensor, test_idx, target)[:, genetic]
mask = (truth > 0) & tensor.observed[test_idx, target_d]

fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(truth[mask], pred[mask], s=7, alpha=0.25, color="#334155")
pos = int(np.where(test_idx == gene_row)[0][0])
ax.scatter([truth[pos]], [pred[pos]], s=90, color="#dc2626", label="CTTNBP2", zorder=5)
ax.set_xlabel("Observed MDD genetic score")
ax.set_ylabel("Predicted MDD genetic score (MDD masked)")
ax.set_title("Zero-shot reconstruction on held-out genes")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "predicted_vs_true.png", dpi=180)
plt.close(fig)

attn = attention_matrix(model, tensor, "CTTNBP2")
labels = [
    d.replace(" disease", "")
    .replace(" mellitus", "")
    .replace("non-alcoholic fatty liver disease", "NAFLD")
    for d in tensor.diseases
]
short = [x[:14] for x in labels]
fig, ax = plt.subplots(figsize=(8, 6.5))
im = ax.imshow(attn, cmap="magma")
ax.set_xticks(range(len(short)), short, rotation=90, fontsize=7)
ax.set_yticks(range(len(short)), short, fontsize=7)
ax.set_title("CTTNBP2: learned disease-to-disease attention")
fig.colorbar(im, ax=ax, fraction=0.046)
fig.tight_layout()
fig.savefig(OUT / "cttbp2_attention.png", dpi=180)
plt.close(fig)

print(json.dumps({k: v for k, v in payload.items() if k != "evaluations"}, indent=2))
for r in results:
    if r["target"] in ("major depressive disorder", "type 2 diabetes mellitus"):
        print(json.dumps(r, indent=2))
print(f"Artifacts written to {OUT}")
