import requests, json, collections
URL="https://api.platform.opentargets.org/api/v4/graphql"
D=json.load(open("data/ot_associations.json"))
eid=[r["ensembl"] for obj in D.values() for r in obj["rows"] if r["symbol"]=="CTTNBP2"][0]
Q='''query cs($efo:String!,$id:String!){
 disease(efoId:$efo){ evidences(ensemblIds:[$id],datasourceIds:["gwas_credible_sets"],size:200){
  rows{ credibleSet{ studyId variant{ id } chromosome position pValueMantissa pValueExponent beta sampleSize studyType } } } } }'''
out={}
for label,dis in [("T2D","type 2 diabetes mellitus"),("MDD","major depressive disorder")]:
    d=requests.post(URL,json={"query":Q,"variables":{"efo":D[dis]["efo"],"id":eid}},timeout=90).json()
    rows=[r["credibleSet"] for r in d["data"]["disease"]["evidences"]["rows"]]
    studies=sorted({r["studyId"] for r in rows})
    best=sorted(rows,key=lambda r:-(r["pValueExponent"] or 0))[:4]
    out[label]={"n_sets":len(rows),"studies":studies,
                "best":[{"variant":r["variant"]["id"],"p":f"{r['pValueMantissa']}e{r['pValueExponent']}","beta":r["beta"],"n":r["sampleSize"]} for r in best]}
    print(label,"credible sets:",len(rows),"distinct studies:",len(studies))
    for b in out[label]["best"]: print("  ",b)
json.dump(out,open("results/CTTNBP2_evidence.json","w"),indent=2)
