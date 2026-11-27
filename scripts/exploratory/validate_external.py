import json
D=json.load(open("data/gwas_catalog_external.json"))
LO,HI=117_600_000,118_100_000
def in_locus(a):
    for loc in a.get("locations") or []:
        try:
            c,p=loc.split(":"); 
            if c=="7" and LO<=int(p)<=HI: return True
        except Exception: pass
    return False
for label in ("T2D","MDD"):
    rows=D[label]
    locus=[a for a in rows if in_locus(a)]
    ct=[a for a in locus if "CTTNBP2" in (a.get("mapped_genes") or [])]
    print(f"\n## {label}: {len(rows)} curated associations; {len(locus)} in chr7:117.6-118.1Mb; {len(ct)} mapped to CTTNBP2")
    for a in sorted(ct,key=lambda x:x.get("p_value") or 1)[:20]:
        print(f"  p={a['p_value']:.2e} study={a['accession_id']} loc={a['locations']} genes={a['mapped_genes']} snp={a.get('snp_effect_allele')} trait={a['reported_trait']}")
    studies=sorted({a["accession_id"] for a in ct})
    print("  distinct studies mapping to CTTNBP2:",len(studies),studies[:20])
json.dump({k:[a for a in v if in_locus(a)] for k,v in D.items()},open("results/external_locus_associations.json","w"),indent=2)
