import requests, json, collections
URL="https://api.platform.opentargets.org/api/v4/graphql"
D=json.load(open("data/ot_associations.json"))
want=["CTTNBP2","LIPC","MAML3","FHIT","NEGR1","SLC39A8"]
sym2eid={r["symbol"]:r["ensembl"] for obj in D.values() for r in obj["rows"]}
eids=[sym2eid[g] for g in want]
QE='''query ev($efo:String!,$ids:[String!]!){
 disease(efoId:$efo){ name evidences(ensemblIds:$ids,datasourceIds:["gwas_credible_sets"],size:200){
  rows{ target{approvedSymbol} score studyId variantRsId beta oddsRatio directionOnTrait publicationYear pValueMantissa pValueExponent } } } }'''
for dis in ["type 2 diabetes mellitus","major depressive disorder","Alzheimer disease","non-alcoholic fatty liver disease"]:
    d=requests.post(URL,json={"query":QE,"variables":{"efo":D[dis]["efo"],"ids":eids}},timeout=90).json()
    if "errors" in d: print("ERR",d["errors"][0]["message"][:200]); continue
    rows=d["data"]["disease"]["evidences"]["rows"]
    print("\n##",dis,"GWAS credible-set evidence rows:",len(rows))
    by=collections.defaultdict(list)
    for r in rows: by[r["target"]["approvedSymbol"]].append(r)
    for g,rs in sorted(by.items()):
        best=sorted(rs,key=lambda x:-x["score"])[:3]
        print(f"  {g:9s} n={len(rs):3d} maxscore={max(x['score'] for x in rs):.2f}",
              [(x["studyId"],round(x["score"],2),x["beta"],x["oddsRatio"],x["directionOnTrait"]) for x in best])

QT='''query t($id:String!){ target(ensemblId:$id){ approvedSymbol
 baselineExpression{ rows{ tissueBiosample{ label } tissueBiosampleParent{ label } median unit specificity_score } } } }'''
print("\n=== Expression ===")
for g in want:
    d=requests.post(URL,json={"query":QT,"variables":{"id":sym2eid[g]}},timeout=90).json()
    if "errors" in d: print(g,"ERR",d["errors"][0]["message"][:100]); continue
    rows=d["data"]["target"]["baselineExpression"]["rows"]
    sel=[r for r in rows if (r["tissueBiosampleParent"] or {}).get("label") in ("Liver","Brain","Adipose tissue","Pancreas") or (r["tissueBiosample"] or {}).get("label") in ("Liver","Brain","Cortex","Hippocampus")]
    brief=sorted({((r["tissueBiosampleParent"] or {}).get("label") or (r["tissueBiosample"] or {}).get("label"),round(r["median"],1) if r["median"] is not None else None) for r in sel})
    print(f"{g:9s} {brief[:14]}")
