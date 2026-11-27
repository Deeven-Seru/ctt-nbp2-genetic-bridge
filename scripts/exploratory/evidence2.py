import json, requests, collections
D=json.load(open("data/ot_associations.json"))
want={"MAML3","CTTNBP2","VPS13C","LIPC","SLC39A8","FHIT","OLFM4","NEGR1"}
eids=sorted({r["ensembl"] for obj in D.values() for r in obj["rows"] if r["symbol"] in want})
URL="https://api.platform.opentargets.org/api/v4/graphql"
Q='''query ev($efo:String!,$ids:[String!]!,$size:Int!){
 disease(efoId:$efo){ name evidences(ensemblIds:$ids,size:$size){
  count rows { datasourceId target{approvedSymbol} studyId score beta oddsRatio pValueMantissa pValueExponent directionOnTrait } } } }'''
for dis in ["type 2 diabetes mellitus","major depressive disorder","Alzheimer disease","Parkinson disease","obesity","non-alcoholic fatty liver disease"]:
    d=requests.post(URL,json={"query":Q,"variables":{"efo":D[dis]["efo"],"ids":eids,"size":1000}},timeout=90).json()
    if "errors" in d: print("ERR",d["errors"][:1]); continue
    ev=d["data"]["disease"]["evidences"]
    print("\n##",dis,"evidence rows:",len(ev["rows"]))
    print("  sources:",dict(collections.Counter(r["datasourceId"] for r in ev["rows"])))
    for r in ev["rows"]:
        if r["datasourceId"] not in ("eva",):
            p=f"{r['pValueMantissa']}e{r['pValueExponent']}" if r['pValueMantissa'] is not None else "?"
            print(f"   {r['target']['approvedSymbol']:9s} {r['datasourceId']:16s} score={r['score']:.2f} p={p:12s} beta={r['beta']} OR={r['oddsRatio']} dir={r['directionOnTrait']} study={str(r['studyId'])[:28]}")
