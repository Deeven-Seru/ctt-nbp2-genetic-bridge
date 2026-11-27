import requests, json
URL="https://api.platform.opentargets.org/api/v4/graphql"
D=json.load(open("data/ot_associations.json"))
eid=[r["ensembl"] for obj in D.values() for r in obj["rows"] if r["symbol"]=="CTTNBP2"][0]
Q='''query cs($efo:String!,$id:String!){
 disease(efoId:$efo){ evidences(ensemblIds:[$id],datasourceIds:["gwas_credible_sets"],size:500){
  rows{ credibleSet{ studyId variant{ id } chromosome position pValueMantissa pValueExponent beta sampleSize } } } } }'''
out={}
for label,dis in [("T2D","type 2 diabetes mellitus"),("MDD","major depressive disorder")]:
    d=requests.post(URL,json={"query":Q,"variables":{"efo":D[dis]["efo"],"id":eid}},timeout=90).json()
    rows=[]
    for r in d["data"]["disease"]["evidences"]["rows"]:
        c=r["credibleSet"]
        rows.append({"variant":c["variant"]["id"],"chr":c["chromosome"],"pos":c["position"],
                     "mantissa":c["pValueMantissa"],"exponent":c["pValueExponent"],
                     "beta":c["beta"],"study":c["studyId"]})
    out[label]=rows
    print(label,len(rows))
json.dump(out,open("data/CTTNBP2_crediblesets.json","w"),indent=2)
