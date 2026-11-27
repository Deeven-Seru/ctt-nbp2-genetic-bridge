import json, pandas as pd, numpy as np
from scipy.stats import spearmanr, hypergeom

D=json.load(open("data/ot_associations.json"))
DISEASES=list(D.keys())
METAB=["type 2 diabetes mellitus","non-alcoholic fatty liver disease","obesity"]
BRAIN=["Alzheimer disease","Parkinson disease","major depressive disorder"]

# gene x disease matrices: genetic association score and literature score
gen={}; lit={}; overall={}
for dis,obj in D.items():
    g={}; l={}; o={}
    for r in obj["rows"]:
        s=r["symbol"]; dts=r["dts"]
        g[s]=max(g.get(s,0), dts.get("genetic_association",0))
        l[s]=max(l.get(s,0), dts.get("literature",0))
        o[s]=max(o.get(s,0), r["overall"])
    gen[dis]=g; lit[dis]=l; overall[dis]=o

G=pd.DataFrame(gen).fillna(0); L=pd.DataFrame(lit).fillna(0); O=pd.DataFrame(overall).fillna(0)
G.to_csv("results/genetic_matrix.csv"); L.to_csv("results/literature_matrix.csv")
print("Genes:",len(G))
print("\n=== Genetic score correlation across diseases (Spearman) ===")
C=pd.DataFrame(index=DISEASES,columns=DISEASES,dtype=float)
for a in DISEASES:
    for b in DISEASES:
        C.loc[a,b]=spearmanr(G[a],G[b]).statistic
print(C.round(3).to_string())
C.to_csv("results/disease_genetic_corr.csv")

print("\n=== Overlap of genetically-supported genes (genetic_association >= 0.7) ===")
S=(G>=0.7)
for i,a in enumerate(DISEASES):
    for b in DISEASES[i+1:]:
        n=len(G); k=int(S[a].sum()); m=int(S[b].sum()); x=int((S[a]&S[b]).sum())
        p=hypergeom.sf(x-1,n,k,m)
        print(f"{a[:28]:28s} {b[:28]:28s} overlap={x:5d} p={p:.2e}")

# metabolic-brain bridge ranking
Gm=G[METAB].max(axis=1); Gb=G[BRAIN].max(axis=1)
Lm=L[METAB].max(axis=1); Lb=L[BRAIN].max(axis=1)
metab_count=(G[METAB]>=0.7).sum(axis=1); brain_count=(G[BRAIN]>=0.7).sum(axis=1)
res=pd.DataFrame({
    "metab_genetic":Gm,"brain_genetic":Gb,
    "metab_lit":Lm,"brain_lit":Lb,
    "metab_hits":metab_count,"brain_hits":brain_count,
    "min_genetic":np.minimum(Gm,Gb),
    "max_lit":np.maximum(Lm,Lb),
})
res["hidden_score"]=res["min_genetic"]*(1-res["max_lit"])

qualified=res[(Gm>=0.7)&(Gb>=0.7)]
print(f"\nGenes with genetic support >=0.7 in both domains: {len(qualified)}")
print("\n=== Top 30 by hidden score (strong genetics, thin literature) ===")
print(qualified.sort_values("hidden_score",ascending=False).head(30).round(3).to_string())
qualified.sort_values("hidden_score",ascending=False).to_csv("results/bridge_genes.csv")
