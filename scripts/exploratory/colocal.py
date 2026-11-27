import requests, json, collections
URL="https://api.platform.opentargets.org/api/v4/graphql"
D=json.load(open("data/ot_associations.json"))
sym2eid={r["symbol"]:r["ensembl"] for obj in D.values() for r in obj["rows"]}
Q='''query cs($efo:String!,$ids:[String!]!){
 disease(efoId:$efo){ evidences(ensemblIds:$ids,datasourceIds:["gwas_credible_sets"],size:300){
  rows{ target{approvedSymbol} credibleSet{ studyId studyLocusId chromosome position locusStart locusEnd
   pValueMantissa pValueExponent beta effectAlleleFrequencyFromSource sampleSize studyType subStudyDescription
   variant{ id } } } } } }'''

def pull(dis, genes):
    ids=[sym2eid[g] for g in genes]
    d=requests.post(URL,json={"query":Q,"variables":{"efo":D[dis]["efo"],"ids":ids}},timeout=90).json()
    if "errors" in d: print("ERR",d["errors"][0]["message"][:200]); return {}
    out=collections.defaultdict(list)
    for r in d["data"]["disease"]["evidences"]["rows"]:
        cs=r["credibleSet"]
        if cs: out[r["target"]["approvedSymbol"]].append(cs)
    return out

genes=["CTTNBP2","FHIT","MAML3","NEGR1","SLC39A8","LIPC","JAZF1"]
t2d=pull("type 2 diabetes mellitus",genes)
mdd=pull("major depressive disorder",genes)
print("=== CTTNBP2 credible sets ===")
for label,src in [("T2D",t2d),("MDD",mdd)]:
    print(f"\n{label}: {len(src.get('CTTNBP2',[]))} credible sets")
    for c in sorted(src.get("CTTNBP2",[]),key=lambda x: -(x["pValueExponent"] or 0)):
        p=f"{c['pValueMantissa']}e{c['pValueExponent']}"
        print(f"  var={c['variant']['id']} chr{c['chromosome']}:{c['position']} region={c['locusStart']}-{c['locusEnd']} p={p} beta={c['beta']} study={c['studyId']} desc={c['subStudyDescription']}")
vt={c["variant"]["id"] for c in t2d.get("CTTNBP2",[])}
vm={c["variant"]["id"] for c in mdd.get("CTTNBP2",[])}
print("\nshared variants T2D ∩ MDD:",vt&vm)
print("T2D variants:",sorted(vt))
print("MDD variants:",sorted(vm))
