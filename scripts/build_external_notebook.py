import nbformat as nbf

cells=[]
def md(s): cells.append(nbf.v4.new_markdown_cell(s.strip()))
def code(s): cells.append(nbf.v4.new_code_cell(s.strip()))

md("""
# SENTRY — External Validation of the CTTNBP2 Hypothesis

**Question:** does the finding survive data sources that were *not* used to build it?

**Sources used here (none fed the original discovery):**
1. **GWAS Catalog REST API v2** — direct curated association pull (release 2026-11-17)
2. **GTEx Portal API v2** — independent eQTL and fine-mapping data (v8)
3. **FinnGen R12** — 486,000 participants, independent Finnish cohort

**Honesty boundary:** a positive result here raises confidence. A negative result here does not automatically kill the biology — it kills the *claim of clinical replication*. This notebook reports both.
""")

code("""
import json, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

CAT = json.load(open("data/gwas_catalog_external.json"))
EXT = json.load(open("data/external_validation.json"))
FG  = json.load(open("results/finngen_locus_panel.json"))
CS  = json.load(open("data/CTTNBP2_crediblesets.json"))

LO, HI = 117_600_000, 118_100_000
MULTI = "GCST90624673"

def in_locus(a):
    for loc in a.get("locations") or []:
        c, p = loc.split(":")
        if c == "7" and LO <= int(p) <= HI:
            return True
    return False

print("External datasets loaded.")
print("  GWAS Catalog : T2D", len(CAT["T2D"]), "associations; MDD", len(CAT["MDD"]))
print("  GTEx eQTL hits:", len(EXT["gtex_rs7807677_eqtl"]))
print("  FinnGen panel variants:", len(FG))
""")

md("""
## E1 — GWAS Catalog direct replication

The original analysis used Open Targets. Here I query the GWAS Catalog directly and ask: how many *independent studies* place a genome-wide significant association inside the CTTNBP2 locus for each trait?
""")

code("""
summary = {}
for lab in ("T2D", "MDD"):
    rows = [a for a in CAT[lab] if in_locus(a)]
    studies = sorted({a["accession_id"] for a in rows if a["accession_id"] != MULTI})
    summary[lab] = {"n_assoc": len(rows), "n_studies": len(studies), "studies": studies}
    print(f"\\n## {lab}: {len(rows)} locus associations from {len(studies)} independent studies")
    for a in sorted(rows, key=lambda x: x["p_value"])[:6]:
        print(f"   p={a['p_value']:.1e}  {a['accession_id']:14s}  {a['locations'][0]:14s}  {a.get('snp_effect_allele')}")
    print("   studies:", ", ".join(studies))

print("\\nJoint multi-trait scan GCST90624673 excluded from independence counts.")
""")

md("""
## E2 — GTEx functional validation (the decisive external test)

A GWAS locus is a neighbourhood, not an address. The question that matters: **does the depression lead variant actually regulate CTTNBP2?** GTEx v8 eQTL data answers this independently.
""")

code("""
eq = pd.DataFrame(EXT["gtex_rs7807677_eqtl"]).sort_values("p")
print("rs7807677 (chr7_117862520_C_T) is a CTTNBP2 eQTL in", len(eq), "tissues:\\n")
print(eq.to_string(index=False))

adipose = eq[eq.tissue == "Adipose_Subcutaneous"]
p_adipose = float(adipose.p.iloc[0]) if len(adipose) else 1.0
print(f"\\nAdipose subcutaneous eQTL p = {p_adipose:.2e}")
print("Brain tissues with eQTL:", [t for t in eq.tissue if t.startswith("Brain")] or "NONE")
""")

code("""
fm = pd.DataFrame(EXT["gtex_adipose_finemap"]).sort_values("pip", ascending=False)
print("GTEx DAP-G fine-mapping, CTTNBP2 in subcutaneous adipose:\\n")
print(fm[["variantId", "pip"]].to_string(index=False))

mdd_lead = "chr7_117862520_C_T_b38"
t2d_leads = {"chr7_117870567_C_T_b38", "chr7_117855613_C_A_b38"}
credible = set(fm.variantId)
print(f"\\nMDD lead in adipose eQTL credible set: {mdd_lead in credible}")
print("T2D leads in adipose eQTL credible set:", sorted(t2d_leads & credible) or "NONE")
print(f"MDD lead PIP = {float(fm.loc[fm.variantId==mdd_lead,'pip'].iloc[0]):.4f}")
print("=> MDD lead is IN the regulatory credible set, but is NOT the top causal eQTL variant.")
""")

md("""
## E3 — LD structure: same signal or two neighbours?

If the T2D and depression lead variants were in near-perfect LD, this would be one shared causal allele. If LD is low, they are two separate signals inside one gene. GTEx LD data decides.
""")

code("""
ld = pd.DataFrame(EXT["gtex_ld_t2d_lead"])

def r2_between(a, b):
    for row in EXT["gtex_ld_t2d_lead"]:
        pair = set(row["pair"].split(","))
        if pair == {a, b}:
            return row["r2"]
    return None

r2 = r2_between("chr7_117862520_C_T_b38", "chr7_117870567_C_T_b38")
print(f"r2(T2D lead rs13239186, MDD lead rs7807677) = {r2:.4f}")
print("Interpretation: related but DISTINCT signals. Shared gene, not proven shared allele.")
print("\\nTop LD proxies of the T2D lead:")
for x in ld.sort_values("r2", ascending=False).head(5).itertuples(index=False):
    print("  ", x.pair, round(x.r2, 4))
""")

md("""
## E4 — FinnGen R12: independent clinical replication attempt

FinnGen is a different population, different cohort, different genotyping. We tested every credible variant at the locus for both type 2 diabetes and depression.
""")

code("""
fg = pd.DataFrame([{
    "variant": r["variant"], "source": r["source"],
    "t2d_p": r["T2D"]["p"], "t2d_beta": r["T2D"]["beta"],
    "dep_p": r["F5_DEPRESSIO"]["p"], "dep_beta": r["F5_DEPRESSIO"]["beta"],
} for r in FG])

GW = 5e-8
print("FinnGen locus panel:\\n")
print(fg.to_string(index=False, float_format=lambda x: f"{x:.4g}"))

gw_t2d = int((fg.t2d_p < GW).sum())
gw_dep = int((fg.dep_p < GW).sum())
nom_t2d = int((fg.t2d_p < 0.05).sum())
nom_dep = int((fg.dep_p < 0.05).sum())
print(f"\\nGenome-wide significant: T2D={gw_t2d}, depression={gw_dep}")
print(f"Nominally significant (p<0.05): T2D={nom_t2d}, depression={nom_dep}")

# Direction check against discovery betas from Open Targets
def disc_beta(pos, trait):
    for r in CS[trait]:
        if str(r["pos"]) == pos and r["beta"] is not None:
            return r["beta"]
    return None

t2d_disc = disc_beta("117870567", "T2D")
mdd_disc = disc_beta("117862520", "MDD")
fg_t2d = float(fg.loc[fg.variant == "7-117870567-C-T", "t2d_beta"].iloc[0])
fg_dep = float(fg.loc[fg.variant == "7-117862520-C-T", "dep_beta"].iloc[0])
print(f"\\nDirection check (discovery beta vs FinnGen beta):")
print(f"  T2D lead : {t2d_disc:+.4f} vs {fg_t2d:+.4f}  -> {'MATCH' if np.sign(t2d_disc)==np.sign(fg_t2d) else 'OPPOSITE'}")
print(f"  MDD lead : {mdd_disc:+.4f} vs {fg_dep:+.4f}  -> {'MATCH' if np.sign(mdd_disc)==np.sign(fg_dep) else 'OPPOSITE'}")

mdd_betas = [r["beta"] for r in CS["MDD"] if str(r["pos"]) == "117862520" and r["beta"] is not None]
print(f"\\nDiscovery MDD betas for rs7807677 across studies: {[round(b,4) for b in mdd_betas]}")
print(f"Sign agreement across discovery studies: {'MIXED' if len(set(np.sign(mdd_betas)))>1 else 'CONSISTENT'}")
""")

md("""
## EXTERNAL VERDICT

This is not a single number. It is a split decision, and the split is the finding.
""")

code("""
checks = {
    "GWAS Catalog: >=5 independent T2D studies": summary["T2D"]["n_studies"] >= 5,
    "GWAS Catalog: >=10 independent MDD studies": summary["MDD"]["n_studies"] >= 10,
    "GTEx: MDD lead is a CTTNBP2 eQTL (p<5e-8)": p_adipose < 5e-8,
    "GTEx: MDD lead in adipose eQTL credible set": mdd_lead in credible,
    "LD: T2D and MDD leads are related (r2>=0.3)": r2 >= 0.3,
    "FinnGen: genome-wide significant replication": (gw_t2d > 0 and gw_dep > 0),
}
for k, v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")

print("\\n" + "="*68)
if all(list(checks.values())[:5]) and not checks["FinnGen: genome-wide significant replication"]:
    print("VERDICT: FUNCTIONALLY VALIDATED, NOT CLINICALLY REPLICATED")
    print("The locus is real and the gene is regulated. FinnGen does not confirm the")
    print("disease effect at genome-wide significance. Drop any claim of replication.")
else:
    print("VERDICT: REQUIRES REVIEW — evidence pattern changed")
print("="*68)
""")

md("""
## What this means

**Survived:** the locus is confirmed in the primary GWAS repository; the depression lead allele measurably changes CTTNBP2 expression in human adipose tissue; the metabolic and mood signals are genetically correlated.

**Did not survive:** the claim that this effect replicates in FinnGen at genome-wide significance. It does not. Effect directions agree, p-values are nominal, and that is all.

**Why FinnGen can fail without killing the biology:** different ancestry, different LD architecture, different depression ascertainment (registry diagnoses, not PGC-case criteria), and notably **no CTTNBP2 brain eQTL in GTEx** — the effect may be peripheral and tissue-specific.

**Additional caveats now on the record:** the MDD lead allele's effect direction is mixed across discovery studies; the T2D and MDD leads are only r² = 0.33, so they are related but not proven identical; and the MDD lead is not the top causal eQTL variant in adipose (PIP 0.056). None of these kill the locus. All of them kill any claim that this is a simple, single-allele, replicated mechanism.

**Next decisive test:** full summary-statistic colocalization (PPH4 > 0.8) in DIAGRAM/PGC and GTEx adipose, then replication in UK Biobank. Until then, this is a *functionally supported hypothesis*, not a replicated finding.
""")

nb = nbf.v4.new_notebook(cells=cells)
nb.metadata = {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
               "language_info": {"name": "python", "version": "3.12"}}
nbf.write(nb, "CTTNBP2_external_validation.ipynb")
print("wrote external validation notebook with", len(cells), "cells")
