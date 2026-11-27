"""Self-supervised cross-disease attention over public gene-disease evidence.

This module implements a small Transformer encoder that treats the 18 diseases
as tokens for each gene.  During pretraining, a subset of disease tokens is
masked and the model reconstructs their evidence channels from the remaining
diseases.  The learned attention therefore encodes which diseases inform one
another about a gene -- a data-driven alternative to hand-built "bridge gene"
scores.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np
import torch
from scipy.stats import spearmanr
from torch import nn

FEATURES = (
    "literature",
    "genetic_association",
    "animal_model",
    "rna_expression",
    "clinical",
    "affected_pathway",
    "genetic_literature",
    "somatic_mutation",
    "overall",
    "novelty",
)


@dataclass
class EvidenceTensor:
    """Dense gene x disease x feature tensor and its observation mask."""

    genes: list[str]
    diseases: list[str]
    values: np.ndarray  # (G, D, F), float32
    observed: np.ndarray  # (G, D), bool
    gene_index: dict[str, int]

    @property
    def feature_index(self) -> dict[str, int]:
        return {name: i for i, name in enumerate(FEATURES)}


def build_evidence_tensor(data_dir: str | Path = "data") -> EvidenceTensor:
    """Assemble the Open Targets gene-disease evidence tensor."""

    root = Path(data_dir)
    payloads = []
    for name in ("ot_associations.json", "ot_panel.json"):
        with open(root / name, encoding="utf-8") as handle:
            payloads.append(json.load(handle))
    combined: dict[str, dict] = {}
    for payload in payloads:
        combined.update(payload)

    diseases = list(combined)
    genes = sorted({row["symbol"] for entry in combined.values() for row in entry["rows"]})
    gene_index = {gene: i for i, gene in enumerate(genes)}
    n_genes, n_diseases = len(genes), len(diseases)
    values = np.zeros((n_genes, n_diseases, len(FEATURES)), dtype=np.float32)
    observed = np.zeros((n_genes, n_diseases), dtype=bool)

    for d, disease in enumerate(diseases):
        for row in combined[disease]["rows"]:
            g = gene_index[row["symbol"]]
            dts = row.get("dts", {}) or {}
            for f, name in enumerate(FEATURES):
                if name in dts:
                    raw = dts[name]
                elif name == "genetic_association" and "genetic" in row:
                    # Panel deposits expose the genetic scalar at top level.
                    raw = row.get("genetic")
                elif name == "overall":
                    raw = row.get("overall", 0.0)
                elif name == "novelty":
                    raw = row.get("novelty", 0.0)
                else:
                    continue
                values[g, d, f] = float(raw) if raw is not None else 0.0
            observed[g, d] = True

    return EvidenceTensor(genes, diseases, values, observed, gene_index)


class AttentionBlock(nn.Module):
    """Pre-norm multi-head self-attention with a feed-forward block."""

    def __init__(self, d_model: int, n_heads: int, dim_ff: int, dropout: float = 0.1):
        super().__init__()
        self.n_heads = n_heads
        self.head_dim = d_model // n_heads
        self.qkv = nn.Linear(d_model, 3 * d_model)
        self.proj = nn.Linear(d_model, d_model)
        self.norm1 = nn.LayerNorm(d_model)
        self.norm2 = nn.LayerNorm(d_model)
        self.ff = nn.Sequential(
            nn.Linear(d_model, dim_ff), nn.GELU(), nn.Dropout(dropout), nn.Linear(dim_ff, d_model)
        )
        self.dropout = nn.Dropout(dropout)

    def forward(self, h: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        b, n, c = h.shape
        q, k, v = self.qkv(h).chunk(3, dim=-1)
        q = q.view(b, n, self.n_heads, self.head_dim).transpose(1, 2)
        k = k.view(b, n, self.n_heads, self.head_dim).transpose(1, 2)
        v = v.view(b, n, self.n_heads, self.head_dim).transpose(1, 2)
        scores = (q @ k.transpose(-2, -1)) / np.sqrt(self.head_dim)
        weights = torch.softmax(scores, dim=-1)
        ctx = (weights @ v).transpose(1, 2).contiguous().view(b, n, c)
        h = self.norm1(h + self.dropout(self.proj(ctx)))
        h = self.norm2(h + self.dropout(self.ff(h)))
        return h, weights


class EvidenceAttention(nn.Module):
    """Transformer encoder over disease tokens for one gene at a time."""

    def __init__(
        self,
        n_diseases: int,
        n_features: int,
        d_model: int = 32,
        n_heads: int = 2,
        n_layers: int = 2,
        dim_ff: int = 64,
        dropout: float = 0.1,
        feature_weights: Sequence[float] | None = None,
    ):
        super().__init__()
        self.input_proj = nn.Linear(n_features, d_model)
        self.disease_emb = nn.Embedding(n_diseases, d_model)
        self.mask_token = nn.Parameter(torch.randn(n_features) * 0.01)
        self.blocks = nn.ModuleList(
            [AttentionBlock(d_model, n_heads, dim_ff, dropout) for _ in range(n_layers)]
        )
        self.output = nn.Linear(d_model, n_features)
        if feature_weights is None:
            feature_weights = [1.0] * n_features
        self.register_buffer("feature_weights", torch.tensor(feature_weights, dtype=torch.float32))

    def forward(
        self, x: torch.Tensor, masked: torch.Tensor, return_attention: bool = False
    ):
        b, n, f = x.shape
        token = self.mask_token.view(1, 1, f).expand(b, n, f)
        inp = torch.where(masked.unsqueeze(-1), token, x)
        h = self.input_proj(inp) + self.disease_emb.weight.unsqueeze(0)
        all_weights = []
        for block in self.blocks:
            h, weights = block(h)
            all_weights.append(weights)
        out = self.output(h)
        if return_attention:
            return out, all_weights
        return out


def train_model(
    tensor: EvidenceTensor,
    train_idx: np.ndarray,
    epochs: int = 60,
    batch_size: int = 256,
    lr: float = 3e-3,
    mask_prob: float = 0.25,
    seed: int = 7,
) -> tuple[EvidenceAttention, list[float]]:
    """Pretrain with masked disease-token reconstruction."""

    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    model = EvidenceAttention(
        n_diseases=len(tensor.diseases),
        n_features=len(FEATURES),
        feature_weights=[2.0 if f == "genetic_association" else 1.0 for f in FEATURES],
    )
    optimizer = torch.optim.Adam(model.parameters(), lr=lr)
    values = torch.from_numpy(tensor.values)
    observed = torch.from_numpy(tensor.observed)
    losses: list[float] = []

    steps_per_epoch = max(1, len(train_idx) // batch_size)
    for _ in range(epochs):
        order = rng.permutation(train_idx)
        for start in range(0, len(order), batch_size):
            idx = order[start : start + batch_size]
            x = values[idx]
            obs = observed[idx]
            keep = obs & (torch.rand_like(obs.float()) >= mask_prob)
            masked = obs & ~keep
            pred = model(x, masked)
            diff = (pred - x) ** 2
            weights = masked.float().unsqueeze(-1) * model.feature_weights.view(1, 1, -1)
            loss = (diff * weights).sum() / weights.sum().clamp(min=1.0)
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            losses.append(float(loss.detach()))
    return model, losses


def train_transfer_model(
    tensor: EvidenceTensor,
    train_idx: np.ndarray,
    epochs: int = 80,
    batch_size: int = 256,
    lr: float = 3e-3,
    d_model: int = 64,
    seed: int = 7,
) -> tuple[EvidenceAttention, list[float]]:
    """Pretrain directly on leave-one-disease-out genetic-score prediction.

    For each sampled gene one observed disease is masked and the network is
    trained to recover that disease's genetic-association score from the
    remaining diseases.  This matches the evaluation task exactly, unlike the
    all-channel masked reconstruction objective in :func:`train_model`.
    """

    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    model = EvidenceAttention(
        n_diseases=len(tensor.diseases),
        n_features=len(FEATURES),
        d_model=d_model,
        n_heads=2,
        n_layers=2,
        dim_ff=128,
    )
    optimizer = torch.optim.Adam(model.parameters(), lr=lr)
    values = torch.from_numpy(tensor.values)
    observed = torch.from_numpy(tensor.observed)
    genetic = tensor.feature_index["genetic_association"]
    losses: list[float] = []

    for _ in range(epochs):
        order = rng.permutation(train_idx)
        for start in range(0, len(order), batch_size):
            idx = order[start : start + batch_size]
            x = values[idx]
            obs = observed[idx]
            chosen = torch.zeros(len(idx), dtype=torch.long)
            for row in range(len(idx)):
                candidates = torch.nonzero(obs[row]).flatten()
                chosen[row] = (
                    candidates[torch.randint(len(candidates), (1,))]
                    if len(candidates)
                    else 0
                )
            masked = torch.zeros_like(obs)
            masked[torch.arange(len(idx)), chosen] = obs[torch.arange(len(idx)), chosen]
            pred = model(x, masked)
            target = x[torch.arange(len(idx)), chosen, genetic]
            estimate = pred[torch.arange(len(idx)), chosen, genetic]
            loss = torch.mean((estimate - target) ** 2)
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
            losses.append(float(loss.detach()))
    return model, losses


def mask_and_predict(
    model: EvidenceAttention,
    tensor: EvidenceTensor,
    rows: np.ndarray,
    disease: str,
) -> np.ndarray:
    """Mask one disease for every row and return reconstructed feature vectors."""

    d = tensor.diseases.index(disease)
    x = torch.from_numpy(tensor.values[rows])
    masked = torch.zeros((len(rows), len(tensor.diseases)), dtype=torch.bool)
    masked[:, d] = True
    model.eval()
    with torch.no_grad():
        pred = model(x, masked)[:, d, :]
    return pred.numpy()


def attention_matrices(
    model: EvidenceAttention, tensor: EvidenceTensor, rows: np.ndarray
) -> np.ndarray:
    """Return averaged first-layer attention for a batch of genes."""

    x = torch.from_numpy(tensor.values[rows])
    masked = torch.zeros((len(rows), len(tensor.diseases)), dtype=torch.bool)
    model.eval()
    with torch.no_grad():
        _, weights = model(x, masked, return_attention=True)
    # weights[0]: (batch, heads, disease, disease). Average over heads.
    return weights[0].mean(dim=1).numpy()


def attention_matrix(
    model: EvidenceAttention, tensor: EvidenceTensor, gene: str
) -> np.ndarray:
    """Return averaged first-layer attention for one gene."""

    g = tensor.gene_index[gene]
    return attention_matrices(model, tensor, np.array([g]))[0]


def evaluate_target(
    model: EvidenceAttention,
    tensor: EvidenceTensor,
    test_idx: np.ndarray,
    target_disease: str,
    gene: str = "CTTNBP2",
) -> dict[str, object]:
    """Leave-one-disease-out benchmark for one target disease.

    The model masks the target for every held-out gene and reconstructs it from
    the other diseases.  Baselines use the single best source disease's
    genetic score.  Attention percentiles are computed over all held-out genes.
    """

    target = tensor.diseases.index(target_disease)
    genetic = tensor.feature_index["genetic_association"]
    truth = tensor.values[test_idx, target, genetic]
    has_truth = tensor.observed[test_idx, target]
    predicted = mask_and_predict(model, tensor, test_idx, target_disease)[:, genetic]

    mask = has_truth & (truth > 0)
    rho = (
        float(spearmanr(predicted[mask], truth[mask]).statistic)
        if mask.sum() > 5 and np.std(truth[mask]) > 0
        else float("nan")
    )

    gene_row = tensor.gene_index[gene]
    pos = int(np.where(test_idx == gene_row)[0][0])
    gene_pred = float(predicted[pos])
    gene_true = float(truth[pos])
    percentile = (
        float((predicted[mask] <= gene_pred).mean() * 100) if mask.sum() > 0 else float("nan")
    )

    attn = attention_matrices(model, tensor, test_idx)  # (n, D, D)
    baseline_rows: list[tuple[float, str, float]] = []
    attention_rows: list[tuple[float, str, float]] = []
    for source, name in enumerate(tensor.diseases):
        if source == target:
            continue
        base_pred = tensor.values[test_idx, source, genetic]
        base_mask = mask & tensor.observed[test_idx, source]
        if base_mask.sum() > 5:
            base_rho = float(spearmanr(base_pred[base_mask], truth[base_mask]).statistic)
            if np.isfinite(base_rho):
                baseline_rows.append((base_rho, name, float(base_pred[pos])))
        source_attn = attn[:, source, target]
        attention_rows.append((float(source_attn[pos]), name, float((source_attn <= source_attn[pos]).mean() * 100)))

    if baseline_rows:
        best_rho, best_source, best_source_score = max(baseline_rows)
    else:
        best_rho, best_source, best_source_score = float("nan"), "", float("nan")
    top_attn_value, top_attn_source, top_attn_percentile = max(attention_rows)
    t2d_attn = next((a for a in attention_rows if a[1] == "type 2 diabetes mellitus"), (0.0, "", 0.0))

    return {
        "target": target_disease,
        "n_test_genes": int(len(test_idx)),
        "n_evaluated": int(mask.sum()),
        "spearman_model": rho,
        "spearman_best_single_source": best_rho,
        "best_source": best_source,
        "gene_pred": gene_pred,
        "gene_true": gene_true,
        "gene_pred_percentile": percentile,
        "gene_attention_top_source": top_attn_source,
        "gene_attention_top_value": top_attn_value,
        "gene_attention_top_percentile": top_attn_percentile,
        "gene_attention_t2d_value": t2d_attn[0],
        "gene_attention_t2d_percentile": t2d_attn[2],
        "best_source_genetic_score": best_source_score,
    }
