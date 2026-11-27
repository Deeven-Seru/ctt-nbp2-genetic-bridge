import requests, json, time, sys
URL="https://api.platform.opentargets.org/api/v4/graphql"
S=requests.Session()

def gql(query, variables):
    for attempt in range(4):
        try:
            r=S.post(URL,json={"query":query,"variables":variables},timeout=90)
            j=r.json()
            if "errors" in j:
                print("GQL ERROR",j["errors"][:1],file=sys.stderr); return None
            return j["data"]
        except Exception as e:
            print("retry",attempt,e,file=sys.stderr); time.sleep(2)
    return None

SEARCH='''query s($q:String!){search(queryString:$q,entityNames:["disease"]){hits{id name}}}'''
terms=["Alzheimer disease","type 2 diabetes mellitus","non-alcoholic fatty liver disease",
       "major depressive disorder","Parkinson disease","obesity"]
ids={}
for t in terms:
    d=gql(SEARCH,{"q":t})
    hits=d["search"]["hits"] if d else []
    exact=[h for h in hits if h["name"].lower()==t.lower()]
    ids[t]=(exact or hits)[0]["id"]
    print(t,"->",ids[t])

QUERY='''query disease($efoId:String!, $page:Pagination) {
 disease(efoId:$efoId){ id name associatedTargets(page:$page){
   count
   rows { score novelty target { id approvedSymbol } datatypeScores { id score } }
 } } }'''

all_data={}
for term,efo in ids.items():
    rows=[]; idx=0; size=1000
    while True:
        d=gql(QUERY,{"efoId":efo,"page":{"index":idx,"size":size}})
        if not d or not d.get("disease"): break
        at=d["disease"]["associatedTargets"]
        batch=at["rows"]
        for r in batch:
            dts={x["id"]:x["score"] for x in (r["datatypeScores"] or [])}
            rows.append({"symbol":r["target"]["approvedSymbol"],"ensembl":r["target"]["id"],
                         "overall":r["score"],"novelty":r["novelty"],"dts":dts})
        if len(rows)>=at["count"] or not batch: break
        idx+=1
        if idx>30: break
    all_data[term]={"efo":efo,"count":len(rows),"rows":rows}
    print(term, "pulled", len(rows))

with open("data/ot_associations.json","w") as f: json.dump(all_data,f)
print("SAVED data/ot_associations.json")
