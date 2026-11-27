import pandas as pd, numpy as np
from scipy.stats import hypergeom
G=pd.read_csv("results/genetic_matrix.csv",index_col=0)
D=list(G.columns)
METAB=["type 2 diabetes mellitus","non-alcoholic fatty liver disease","obesity"]
BRAIN=["Alzheimer disease","Parkinson disease","major depressive disorder"]
print("=== Top-N overlap enrichment ===")
for N in [100,250,500,1000]:
    print(f"\n-- top {N} genes per disease --")
    tops={d:set(G[d].nlargest(N).index) for d in D}
    for i,a in enumerate(D):
        for b in D[i+1:]:
            x=len(tops[a]&tops[b]); p=hypergeom.sf(x-1,len(G),N,N)
            if p<0.01: print(f"  {a[:26]:26s} {b[:26]:26s} shared={x:4d} p={p:.1e}")
print("\n=== Metabolic vs Brain domain enrichment ===")
for N in [100,250,500,1000,2000]:
    mt=set(G[METAB].max(axis=1).nlargest(N).index)
    bt=set(G[BRAIN].max(axis=1).nlargest(N).index)
    x=len(mt&bt); p=hypergeom.sf(x-1,len(G),N,N)
    print(f"  N={N:4d} shared={x:3d} p={p:.2e}  genes={sorted(mt&bt)[:20]}")
