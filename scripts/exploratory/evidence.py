import json, requests
D=json.load(open("data/ot_associations.json"))
want={"MAML3","CTTNBP2","VPS13C","LIPC","SLC39A8","FHIT","OLFM4","NEGR1"}
eids=set()
for dis,obj in D.items():
    for r in obj["rows"]:
        if r["symbol"] in want: eids.add(r["ensembl"])
eids=sorted(eids)
print("ensembl ids:",eids)
URL="https://api.platform.opentargets.org/api/v4/graphql"
Q='''query ev($efo:String!,$ids:[String!]!){
 disease(efoId:$efo){ name evidences(ensemblIds:$ids,size:100){
  count rows { datasourceId datatypeId target{approvedSymbol} studyId studyOverview score
   pValueMantissa pValueExponent beta oddsRatio directionOnTrait publicationYear } } } }'''
for dis in ["type 2 diabetes mellitus","major depressive disorder","Alzheimer disease","Parkinson disease","obesity","non-alcoholic fatty liver disease"]:
    d=requests.post(URL,json={"query":Q,"variables":{"efo":D[dis]["efo"],"ids":eids}},timeout=90).json()
    if "errors" in d: print("ERR",d["errors"][:1]); continue
    ev=d["data"]["disease"]["evidences"]
    print("\n##",dis,"evidence count",ev["count"])
    for r in ev["rows"]:
        if r["datasourceId"] in ("gwas_catalog","finngen","ukbiobank","genetics_portal","uniprot","clinvar","eva","cosmic"):
            p=f"{r['pValueMantissa']}e{r['pValueExponent']}" if r['pValueMantissa'] is not None else "?"
            print(f"  {r['target']['approvedSymbol']:9s} {r['datasourceId']:14s} p={p:12s} beta={r['beta']} OR={r['oddsRatio']} dir={r['directionOnTrait']} study={str(r['studyId'])[:30]}")
