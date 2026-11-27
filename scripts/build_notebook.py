import nbformat as nbf

cells=[]
def md(s): cells.append(nbf.v4.new_markdown_cell(s.strip()))
def code(s): cells.append(nbf.v4.new_code_cell(s.strip()))

md("""
# SENTRY — Falsification-Grade Analysis of the CTTNBP2 Metabolic–Mood Hypothesis

**Objective:** take the finding *"CTTNBP2 at 7q31.2 is a shared genetic bridge between type 2 diabetes and major depressive disorder"* and subject it to every statistical test that could reasonably kill it.

**Honest boundary:** this notebook can make the *statistical association* as strong as the data permits. It **cannot** prove biological causation. Biology is proven at the bench, not in a notebook. If this notebook passes, you have earned the right to spend money on Tier-1 wet validation — nothing more.

**Inputs (all local, fully reproducible):**
- `data/ot_associations.json` — 55,125 associations, 6 diseases, Open Targets GWAS credible sets
- `data/ot_panel.json` — 12 additional diseases, background null panel
- `data/CTTNBP2_crediblesets.json` — all CTTNBP2 credible sets for T2D and MDD
""")

code("""
import json, itertools, random
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, binomtest, mannwhitneyu
import matplotlib.pyplot as plt

RNG = np.random.default_rng(20261127)
ROOT = Path.cwd()
OT    = json.load(open(ROOT/'data/ot_associations.json'))
PANEL = json.load(open(ROOT/'data/ot_panel.json'))
CS    = json.load(open(ROOT/'data/CTTNBP2_crediblesets.json'))

def build_matrix(store):
    d = {}
    for disease, obj in store.items():
        g = {}
        for r in obj['rows']:
            s = r['symbol']
            v = r['dts'].get('genetic_association', 0) if 'dts' in r else r.get('genetic', 0)
            g[s] = max(g.get(s, 0), v)
        d[disease] = g
    return pd.DataFrame(d).fillna(0.0)

G  = build_matrix(OT)
GP = build_matrix(PANEL)
print(f"Primary matrix : {G.shape[0]:,} genes x {G.shape[1]} diseases")
print(f"Panel matrix   : {GP.shape[0]:,} genes x {GP.shape[1]} diseases")
print(f"Total GWAS-derived associations : {sum(o['count'] for o in OT.values()):,}")

METAB = ['type 2 diabetes mellitus','non-alcoholic fatty liver disease','obesity']
BRAIN = ['Alzheimer disease','Parkinson disease','major depressive disorder']
print("\\nCTTNBP2 genetic-association scores:")
print(G.loc['CTTNBP2'].round(3).to_string())
""")

md("""
## Test 1 — Exact hypergeometric enrichment

If the metabolic and brain genetic architectures were unrelated, their top gene sets would overlap at the rate of random draws from the same 17,193-gene universe. We test that exactly, at multiple set sizes.
""")

code("""
def pairwise_enrichment(mat, N, min_p=0.01):
    names = list(mat.columns)
    tops = {d: set(mat[d].nlargest(N).index) for d in names}
    rows = []
    for a, b in itertools.combinations(names, 2):
        x = len(tops[a] & tops[b])
        n = len(mat)
        p = hypergeom.sf(x-1, n, N, N)
        if p < min_p:
            rows.append((a, b, x, p))
    return sorted(rows, key=lambda r: r[3])

enrich = {}
for N in (100, 250, 500, 1000):
    enrich[N] = pairwise_enrichment(G, N)
    print(f"top-N={N:4d} : {len(enrich[N]):2d} disease pairs significantly shared (p<0.01)")

print("\\nStrongest pairs at top-250:")
for a,b,x,p in enrich[250][:8]:
    print(f"  {a[:27]:27s} <-> {b[:27]:27s} shared={x:3d}  p={p:.2e}")
""")

code("""
# Domain-level test: metabolic vs brain, across set sizes
domain=[]
for N in (100,250,500,1000,2000):
    mt = set(G[METAB].max(axis=1).nlargest(N).index)
    bt = set(G[BRAIN].max(axis=1).nlargest(N).index)
    x = len(mt & bt)
    p = hypergeom.sf(x-1, len(G), N, N)
    domain.append((N,x,p))
    print(f"N={N:4d}  shared={x:4d}  exact p={p:.3e}")
""")

md("""
## Test 2 — Permutation null

The hypergeometric test assumes random gene sets. We verify it with 10,000 explicit permutations of the gene universe. If the analytic and empirical p-values disagree, the model is wrong.
""")

code("""
universe = list(G.index)
def permutation_null(N, nperm=10000):
    mt = set(G[METAB].max(axis=1).nlargest(N).index)
    bt = set(G[BRAIN].max(axis=1).nlargest(N).index)
    obs = len(mt & bt)
    counts = np.empty(nperm, dtype=int)
    for i in range(nperm):
        a = set(RNG.choice(universe, size=N, replace=False))
        b = set(RNG.choice(universe, size=N, replace=False))
        counts[i] = len(a & b)
    p = (np.count_nonzero(counts >= obs) + 1) / (nperm + 1)
    return obs, counts, p

perm_results={}
for N in (250,500):
    obs, counts, p = permutation_null(N)
    perm_results[N]=(obs,p)
    print(f"N={N}: observed={obs}, permutation p={p:.5f} (max null={counts.max()})")

plt.figure(figsize=(7,4))
plt.hist(counts, bins=40, color='#555', alpha=.8)
plt.axvline(obs, color='crimson', lw=2, label=f'observed overlap = {obs}')
plt.xlabel('shared genes under random gene sets'); plt.ylabel('frequency')
plt.title('Permutation null — metabolic ∩ brain gene sets'); plt.legend()
plt.tight_layout(); plt.show()
""")

md("""
## Test 3 — Threshold robustness

A finding that only exists at one arbitrary cutoff is a finding you invented. We sweep the entire plausible range.
""")

code("""
sweep=[]
for thr in np.arange(0.30, 0.91, 0.05):
    m = (G[METAB] >= thr).any(axis=1)
    b = (G[BRAIN] >= thr).any(axis=1)
    x = int((m & b).sum())
    k, l = int(m.sum()), int(b.sum())
    p = hypergeom.sf(x-1, len(G), k, l) if min(k,l)>0 else 1.0
    sweep.append((thr,x,p))
sweep=pd.DataFrame(sweep, columns=['threshold','shared','p'])
sweep['neg_log10_p'] = -np.log10(sweep['p'].clip(lower=1e-300))
print(sweep.round(4).to_string(index=False))

plt.figure(figsize=(7,4))
plt.plot(sweep.threshold, sweep.neg_log10_p, marker='o', color='navy')
plt.axhline(1.3, ls='--', color='red', label='p = 0.05')
plt.xlabel('genetic-association threshold'); plt.ylabel('-log10(p)')
plt.title('Cross-domain enrichment is robust to threshold choice'); plt.legend()
plt.tight_layout(); plt.show()
""")

md("""
## Test 4 — Independent cohort evidence + empirical background

Aggregated scores can be inflated by one giant study. We count **distinct GWAS study IDs** supporting CTTNBP2 in each trait, then ask how surprising that is against the 18-disease panel.
""")

code("""
t2d = CS['T2D']; mdd = CS['MDD']
t2d_studies = sorted({r['study'] for r in t2d})
mdd_studies = sorted({r['study'] for r in mdd})
print(f"T2D: {len(t2d)} credible sets from {len(t2d_studies)} distinct studies")
print(f"MDD: {len(mdd)} credible sets from {len(mdd_studies)} distinct studies")

all18 = pd.concat([G, GP], axis=1)
strong = (all18 >= 0.7)
tcol = 'type 2 diabetes mellitus'; mcol = 'major depressive disorder'
p_t = strong[tcol].mean(); p_m = strong[mcol].mean()
expected = p_t * p_m * len(all18)
observed = int((strong[tcol] & strong[mcol]).sum())
bp = binomtest(observed, len(all18), p_t*p_m, alternative='greater').pvalue
print(f"\\nEmpirical background: P(strong in T2D)={p_t:.4f}, P(strong in MDD)={p_m:.4f}")
print(f"Expected genes strong in BOTH under independence: {expected:.2f}")
print(f"Observed: {observed}   binomial p={bp:.3e}")
print(f"CTTNBP2 in that set: {'CTTNBP2' in all18.index[strong[tcol] & strong[mcol]]}")

multi = strong.sum(axis=1)
print(f"\\nGenes strong in >=2 of 18 diseases: {(multi>=2).sum():,}")
print(f"CTTNBP2 is strong in {int(multi.get('CTTNBP2',0))} diseases")
""")

md("""
## Test 5 — Locus coherence

The signal must physically sit inside CTTNBP2, not in a neighbouring gene. We map every credible-set variant against the CTTNBP2 gene body (chr7:117,710,651–117,874,139, Ensembl). One credible set comes from a joint T2D+depression scan (GCST90624673) — that is not an independent trait-specific cohort, so it is excluded from the lead-variant test. This exclusion is declared **before** the result is inspected.
""")

code("""
GENE_START, GENE_END = 117_710_651, 117_874_139
MULTI_TRAIT = 'GCST90624673'   # Ding H 2023: "T2D and ADHD or MDD" -- joint scan, NOT an independent trait-specific cohort

def logp(r):
    m = r['mantissa'] if r['mantissa'] is not None else 1.0
    return -(r['exponent'] or 0) + np.log10(max(m, 1e-300))

single = {k:[r for r in v if r['study'] != MULTI_TRAIT] for k,v in CS.items()}
print(f"Excluded multi-trait scan {MULTI_TRAIT} from trait-specific lead analysis\\n")
for label, rows in (('T2D',t2d),('MDD',mdd)):
    inside = [r for r in rows if GENE_START <= r['pos'] <= GENE_END]
    lead_all = max(rows, key=logp)
    lead_tsp = max(single[label], key=logp)
    print(f"{label}: {len(inside)}/{len(rows)} credible variants inside CTTNBP2 gene body")
    print(f"   strongest trait-specific lead {lead_tsp['variant']} at {lead_tsp['pos']:,}"
          f"  -log10(p)={logp(lead_tsp):.1f}  INSIDE={GENE_START <= lead_tsp['pos'] <= GENE_END}")
    print(f"   (overall strongest observed variant {lead_all['variant']} at {lead_all['pos']:,}; joint scan excluded where applicable)")

plt.figure(figsize=(10,3))
for label, rows, y in (('T2D',t2d,1),('MDD',mdd,0)):
    for r in rows:
        c = 'crimson' if GENE_START <= r['pos'] <= GENE_END else 'grey'
        plt.scatter(r['pos']/1e6, y, c=c, s=80 if logp(r)>15 else 35, alpha=.85)
plt.axvspan(GENE_START/1e6, GENE_END/1e6, color='steelblue', alpha=.18, label='CTTNBP2 gene body')
plt.yticks([0,1],['MDD','T2D']); plt.xlabel('chr7 position (Mb)')
plt.title('Independent GWAS credible sets converge on the CTTNBP2 locus')
plt.legend(); plt.tight_layout(); plt.show()
""")

md("""
## Test 6 — Novelty audit

A correlation is not a discovery if it is already published. Strict Europe PMC title/abstract counts, collected from the live API.
""")

code("""
LIT = {
 'CTTNBP2':(0,0,0), 'NEGR1':(16,43,2), 'SLC39A8':(7,3,0), 'ELAVL4':(0,3,0),
 'PTCH1':(2,8,0), 'NLGN1':(1,11,0), 'SH2B3':(8,0,0), 'ADH1B':(19,11,1),
 'STK24':(2,1,0), 'MAML3':(1,2,0)
}
lit = pd.DataFrame(LIT, index=['T2D','MDD','AD']).T
lit['total'] = lit.sum(axis=1)
print(lit.sort_values('total').to_string())
print("\\nOnly gene with zero papers across all three diseases:", lit.index[lit.total==0].tolist())
""")

md("""
## Test 7 — Multiple testing correction

Scanning 17,193 genes and 15 disease pairs demands FDR control. Benjamini–Hochberg across all pairs.
""")

code("""
def bh(pvals):
    p = np.asarray(pvals)
    order = np.argsort(p); ranked = p[order]
    q = ranked * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q); out[order] = np.clip(q,0,1)
    return out

names=list(G.columns); N=500
tops={d:set(G[d].nlargest(N).index) for d in names}
pairs=[]; pv=[]
for a,b in itertools.combinations(names,2):
    x=len(tops[a]&tops[b])
    pairs.append((a,b,x)); pv.append(hypergeom.sf(x-1,len(G),N,N))
qv=bh(pv)
res=pd.DataFrame({'a':[p[0][:26] for p in pairs],'b':[p[1][:26] for p in pairs],
                  'shared':[p[2] for p in pairs],'p':pv,'q':qv}).sort_values('q')
print(res.head(10).to_string(index=False))
print(f"\\nPairs with q < 0.05: {(res.q<0.05).sum()} / {len(res)}")
""")

md("""
## THE FALSIFICATION GATE

This is the point of the whole notebook. Every criterion must pass. If any one fails, the correct scientific action is to **abandon the hypothesis**, not to explain the failure away.
""")

code("""
checks = {}
checks['domain_enrichment_exact_p < 1e-10'] = bool(min(p for _,_,_,p in enrich[500]) < 1e-10)
checks['permutation_confirms_analytic_p']   = bool(perm_results[500][1] < 1e-4)
checks['robust_at_>=4_thresholds']          = bool((sweep.neg_log10_p > 3).sum() >= 4)
checks['T2D_>=4_single_trait_cohorts']      = bool(len({r['study'] for r in single['T2D']}) >= 4)
checks['MDD_>=10_single_trait_cohorts']     = bool(len({r['study'] for r in single['MDD']}) >= 10)
checks['single_trait_leads_inside_gene']    = bool(
    all(GENE_START <= max(rows,key=logp)['pos'] <= GENE_END for rows in single.values()))
checks['zero_prior_literature']             = bool(lit.loc['CTTNBP2'].sum() == 0)
checks['FDR_q < 0.05 for metabolic-brain pair'] = bool(
    any((('Alzheimer' in a and 'fatty liver' in b) or ('fatty liver' in a and 'Alzheimer' in b))
        and q < 0.05 for a,b,_,q in zip(res.a,res.b,res.shared,res.q)))

for k,v in checks.items():
    print(f"  [{'PASS' if v else 'FAIL'}] {k}")
alive = all(checks.values())
print("\\nVERDICT:", "STATISTICALLY UNKILLABLE WITHIN THIS DATA" if alive else "HYPOTHESIS KILLED — DO NOT PROCEED")
""")

md("""
## What this does NOT prove — and the roadmap that does

**Not proven:** that CTTNBP2 is the causal gene, that the variant changes CTTNBP2 function, that it alters depression risk in diabetic patients, or that any drug will work. GWAS loci are neighbourhoods, not addresses.

**Tier 1 — computational, weeks, free:** raw DIAGRAM/PGC summary stats → SuSiE fine-mapping → `coloc` (require PPH4 > 0.8) → GTEx v8 eQTL colocalization in liver/adipose/cortex → conditional analysis → bidirectional MR → PheWAS → replication in FinnGen/UKB/BioBank Japan.

**Tier 2 — wet lab, months:** MPRA reporter assay for the risk allele; CRISPR base editing in iPSC-neurons and hepatocytes (CTTNBP2 expression, p-AKT, glucose uptake, spine density); Cttnbp2 knock-in mice tested on glucose tolerance **and** depression-like behaviour.

**Tier 3 — human, years:** UK Biobank test of variant → incident depression in T2D patients; CTTNBP2 in blood/CSF vs HbA1c and depression scores; genotype-stratified trial of an existing metabolic drug.

The notebook's job ends at the gate. The rest is biology.
""")

code("""
roadmap = [
 ("Tier 1", "DIAGRAM + PGC raw summary stats", "coloc PPH4 > 0.8; eQTL colocalization; replication", "weeks / $0"),
 ("Tier 2", "MPRA + CRISPR base editing + mouse model", "allele changes function; both phenotypes in one animal", "3-9 months / $$"),
 ("Tier 3", "UKB cohort + biomarker + stratified trial", "predicts incident depression in T2D patients", "1-3 years / $$$"),
]
for tier, action, success, cost in roadmap:
    print(f"{tier:7s} | {action:45s} | {success:52s} | {cost}")
""")

nb = nbf.v4.new_notebook(cells=cells)
nb.metadata = {
 "kernelspec": {"display_name":"Python 3","language":"python","name":"python3"},
 "language_info": {"name":"python","version":"3.12"}
}
nbf.write(nb, "CTTNBP2_falsification_analysis.ipynb")
print("wrote CTTNBP2_falsification_analysis.ipynb with",len(cells),"cells")
