"""Command-line reproduction of the reported colocalization analysis."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .coloc import coloc_abf, prepare, prior_sensitivity
from .io import load_locus_data

PAIRS = {
    "MDD_vs_GTEx_adipose_eQTL": ("mdd", "gtex_adipose"),
    "T2D_vs_GTEx_adipose_eQTL": ("t2d", "gtex_adipose"),
    "T2D_vs_GTEx_fibroblast_eQTL": ("t2d", "gtex_fibroblast"),
    "T2D_vs_MDD": ("t2d", "mdd"),
}


def main(argv: list[str] | None = None) -> int:
    """Run all colocalization pairs and write the posterior table to JSON."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", default="data", help="directory containing raw locus inputs")
    parser.add_argument("--out", default="results/coloc_results.json", help="output JSON path")
    args = parser.parse_args(argv)

    raw = load_locus_data(args.data_dir)
    prepared = {
        "t2d": prepare(raw["t2d"], "SNP", "b", se_col="se"),
        "mdd": prepare(raw["mdd"], "hm_rsid", "hm_beta", p_col="p_value"),
        "gtex_adipose": prepare(raw["gtex_adipose"], "snpId", "nes", p_col="pValue"),
        "gtex_fibroblast": prepare(raw["gtex_fibroblast"], "snpId", "nes", p_col="pValue"),
    }

    output: dict[str, dict[str, object]] = {}
    print(f"{'pair':36s} {'n':>5s} {'PPH3':>9s} {'PPH4':>9s}  verdict")
    print("-" * 78)
    for name, (left, right) in PAIRS.items():
        result = coloc_abf(prepared[left], prepared[right])
        output[name] = {
            "n_variants": result.n_variants,
            **{key: round(float(value), 6) for key, value in result.posteriors.items()},
            "verdict": result.verdict(),
        }
        print(
            f"{name:36s} {result.n_variants:5d} {result.pph3:9.5f} "
            f"{result.pph4:9.5f}  {result.verdict()}"
        )

    print("\nPrior variance sensitivity (PPH4):")
    for name, (left, right) in PAIRS.items():
        sens = prior_sensitivity(prepared[left], prepared[right])
        output[name]["sensitivity"] = {str(k): round(v, 6) for k, v in sens.items()}
        print(f"  {name:36s} " + "  ".join(f"V={k}:{v:.4f}" for k, v in sens.items()))

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2)
    print(f"\nWrote {out_path}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
