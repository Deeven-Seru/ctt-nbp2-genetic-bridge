import requests, json, collections, pandas as pd
URL="https://api.platform.opentargets.org/api/v4/graphql"
D=json.load(open("data/ot_associations.json"))
G=pd.read_csv("results/genetic_matrix.csv",index_col=0)
METAB=["type 2 diabetes mellitus","non-alcoholic fatty liver disease","obesity"]
BRAIN=["Alzheimer disease","Parkinson disease","major depressive disorder"]
mt=set(G[METAB].max(axis=1).nlargest(500).index); bt=set(G[BRAIN].max(axis=1).nlargest(500).index)
genes=sorted(mt&bt)
sym2eid={r["symbol"]:r["ensembl"] for obj in D.values() for r in obj["rows"]}
ids=[sym2eid[g] for g in genes if g in sym2eid]
print("scanning",len(ids),"genes")
Q='''query cs($efo:String!,$ids:[String!]!){
 disease(efoId:$efo){ evidences(ensemblIds:$ids,datasourceIds:["gwas_credible_sets"],size:500){
  rows{ target{approvedSymbol} credibleSet{ studyId variant{ id } pValueMantissa pValueExponent chromosome position } } } } }'''
data={}
for dis in METAB+BRAIN:
    d=requests.post(URL,json={"query":Q,"variables":{"efo":D[dis]["efo"],"ids":ids}},timeout=120).json()
    if "errors" in d: print("ERR",dis,d["errors"][0]["message"][:100]); continue
    rows=d["data"]["disease"]["evidences"]["rows"]
    data[dis]=[(r["target"]["approvedSymbol"],r["credibleSet"]["variant"]["id"],r["credibleSet"]["studyId"],
                -(r["credibleSet"]["pValueExponent"] or 0) + __import__("math").log10(max(r["credibleSet"]["pValueMantissa"] or 1,1e-300))) for r in rows if r["credibleSet"]]
    print(dis,len(data[dis]))

# index variant -> (genes, studies, minp) per domain
def index(diseases):
    idx=collections.defaultdict(lambda:{"genes":set(),"studies":set(),"p":-1e9})
    for dis in diseases:
        for gene,var,study,p in data.get(dis,[]):
            e=idx[var]; e["genes"].add(gene); e["studies"].add(study); e["p"]=max(e["p"],p)
    return idx
mi=index(METAB); bi=index(BRAIN)
shared=set(mi)&set(bi)
print("\nshared variants across domains:",len(shared))
rank=[]
for v in shared:
    m=mi[v]; b=bi[v]
    rank.append((len(m["studies"])+len(b["studies"]), v, sorted(m["genes"]&b["genes"]), sorted(m["genes"]), sorted(b["genes"]), m["p"], b["p"], len(m["studies"]&b["studies"])))
rank.sort(reverse=True)
for r in rank[:30]:
    print(f"var={r[1]:26s} sharedgene={r[2]} nstudies={r[0]} mLogP={r[5]:.1f} bLogP={r[6]:.1f} same_study={r[7]} mgene={r[3][:4]} bgene={r[4][:4]}")
