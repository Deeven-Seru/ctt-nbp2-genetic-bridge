# CTTNBP2 genetic bridge — reproducible research package

**Author:** Deeven Seru — deevenseru11@gmail.com
**Preprint:** [`paper/paper.pdf`](paper/paper.pdf) — not peer reviewed.

Hypothesis under test: **CTTNBP2 (chr7q31.2) is a shared genetic bridge between type 2 diabetes (T2D) and major depressive disorder (MDD).**

The package reports a gene-level convergence with a depression-specific regulatory mechanism, and it explicitly rejects the stronger claim that the two diseases share one causal variant.

## Repository layout

```
src/cttnbp2/          Reusable Python package (canonical coloc engine + IO + CLI)
scripts/              Generators and data-collection entry points
scripts/exploratory/  One-off probe scripts retained for provenance
tests/                Unit/regression tests for the coloc engine
paper/                LaTeX source and compiled PDF preprint
data/                 Public-data extracts (see data/README.md)
results/              Exported tables and posterior probabilities
*.ipynb, *.html       Executed notebooks and readable reports
```

Top-level notebooks stay at the repository root because their relative paths assume that location.

## Quickstart

```bash
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"

make test        # unit tests for the canonical coloc engine
make coloc       # regenerate results/coloc_results.json
make notebooks   # rebuild and re-execute all three notebooks
make paper       # compile paper/paper.pdf (requires tectonic)
```

Without `make`:

```bash
PYTHONPATH=src .venv/bin/python -m unittest discover -s tests -v
PYTHONPATH=src .venv/bin/python -m cttnbp2.cli
```

## Headline results

### Internal falsification (Open Targets)

| Test | Method | Result |
|---|---|---|
| Domain convergence | Exact hypergeometric, N=100–2000 | p = 7.9e-81 at N=2000 |
| Permutation null | 10,000 draws | p = 1e-4 (empirical floor) |
| Empirical background | 18-disease panel | 0.74 expected, 7 observed; p=1.3e-5 |
| Independent cohorts | Distinct GWAS study IDs | 4 single-trait T2D, 11 single-trait MDD |
| Novelty | Strict Europe PMC title/abstract | 0 prior CTTNBP2–T2D or CTTNBP2–depression papers |
| Multiple testing | Benjamini–Hochberg | q = 1.3e-28 |

### External validation

| Source | Test | Result |
|---|---|---|
| GWAS Catalog | Independent studies at locus | 6 T2D, 16 MDD (excluding multi-trait GCST90624673) |
| GTEx v8 | rs7807677 CTTNBP2 eQTL | 8 tissues; adipose p=1.9e-10; no brain eQTL |
| GTEx v8 | Adipose credible set | MDD lead PIP=0.056; top PIP=0.307 |
| GTEx v8 | LD between leads | r²=0.333 |
| FinnGen R12 | Clinical replication | 0/12 variants genome-wide significant |

### Canonical colocalization on raw summary statistics

Priors p1=p2=1e-4, p12=1e-5; prior effect variance V=0.15 (sensitivity V=0.05–0.50); engine validated on simulated shared and distinct causal variants.

| Pair | Shared rsIDs | PPH3 (distinct) | PPH4 (shared) | Call |
|---|---:|---:|---:|---|
| MDD vs GTEx adipose eQTL | 113 | 0.0577 | **0.9419** | **Colocalized** |
| T2D vs GTEx adipose eQTL | 108 | 0.2657 | 0.7152 | Suggestive only |
| T2D vs GTEx fibroblast eQTL | 375 | 0.9885 | 0.0112 | Not colocalized |
| T2D vs MDD | 664 | 0.6883 | 0.3095 | Not colocalized |

**Verdict:** mechanism supported, single-shared-allele claim rejected. Depression's signal and the CTTNBP2 adipose eQTL are the same causal variant; T2D and MDD converge on the same gene through different variants.

## Methods audit — is attention all you need in biology?

Companion preprint: [`paper/benchmark.pdf`](paper/benchmark.pdf). A leave-one-disease-out benchmark over 18 diseases and 18,340 genes (CTTNBP2 held out), with literature residualization and a permutation null.

| Method | Raw mean Spearman | Literature-de-biased |
|---|---:|---:|
| Best single source (optimistic ceiling) | 0.154 | 0.177 |
| Correlation-weighted co-association | 0.348 | 0.333 |
| Ridge on 17 sources | 0.359 | 0.350 |
| Truncated SVD + ridge | 0.341 | 0.329 |
| Self-supervised attention (3 seeds) | **0.366** | n/a |
| Literature score alone (6 diseases) | 0.275 | n/a |

- Cross-disease signal is real: multi-disease methods reach ~2.3× the best single-source ceiling.
- **Attention does not beat ridge** (Δρ=0.007, 12/18 wins, Wilcoxon p=0.18). It only reliably beats raw co-association (p=0.048). On the six literature-rich diseases it loses to ridge (0.335 vs 0.367).
- Literature predicts genetic-score magnitude among genetically supported genes (ρ=0.275), but residualization retains 97.5% of ridge performance — so a non-literature signal survives.
- CTTNBP2 is rank 1/530 on the T2D×MDD genetic product both raw and de-biased, **but the permutation null says that is not exceptional** (p=0.17 and p=0.067). The Open Targets ranking was uncalibrated; the claim rests on raw-GWAS colocalization, not the rank.

Reproduce with `make benchmark` and `make audit`. The reusable controls are `src/cttnbp2/attention.py` and `src/cttnbp2/pleiotropy.py`; all 14 tests pass via `make test`.

## Boundary

This is statistical genetics, not clinical validation. No brain eQTL was detected, FinnGen did not replicate at genome-wide significance, effect sizes are small, and no functional experiments were performed. The finding is a target-discovery lead, not a cure, a diagnostic test, or proof of biological causality.

## Data and large files

All inputs are public and documented in [`data/README.md`](data/README.md). The 129 MB raw T2D summary-statistic file exceeds GitHub's file-size limit and is excluded; re-download commands are provided there.

## License

Code: MIT (see `LICENSE`). Preprint text: © 2026 Deeven Seru.
