import requests, json, time, sys
URL="https://api.platform.opentargets.org/api/v4/graphql"
S=requests.Session()
def gql(q,v):
    for a in range(4):
        try:
            j=S.post(URL,json={"query":q,"variables":v},timeout=90).json()
            if "errors" in j: print("ERR",j["errors"][0]["message"][:80],file=sys.stderr); return None
            return j["data"]
        except Exception as e: time.sleep(2)
    return None
SEARCH='''query s($q:String!){search(queryString:$q,entityNames:["disease"]){hits{id name}}}'''
terms=["schizophrenia","bipolar disorder","coronary artery disease","hypertension",
       "atrial fibrillation","stroke","asthma","rheumatoid arthritis","inflammatory bowel disease",
       "multiple sclerosis","chronic kidney disease","type 1 diabetes mellitus"]
ids={}
for t in terms:
    d=gql(SEARCH,{"q":t}); hits=d["search"]["hits"] if d else []
    ex=[h for h in hits if h["name"].lower()==t.lower()]
    ids[t]=(ex or hits)[0]["id"]; print(t,"->",ids[t])
Q='''query d($efo:String!,$page:Pagination){ disease(efoId:$efo){ name associatedTargets(page:$page){
 count rows{ score target{approvedSymbol} datatypeScores{id score} } } } }'''
out={}
for term,efo in ids.items():
    rows=[]; idx=0
    while True:
        d=gql(Q,{"efo":efo,"page":{"index":idx,"size":1000}})
        if not d or not d.get("disease"): break
        at=d["disease"]["associatedTargets"]; b=at["rows"]
        for r in b:
            dts={x["id"]:x["score"] for x in (r["datatypeScores"] or [])}
            if dts.get("genetic_association",0)>0:
                rows.append({"symbol":r["target"]["approvedSymbol"],"genetic":dts["genetic_association"]})
        if len(rows)>=at["count"] or not b or idx>25: break
        idx+=1
    out[term]={"efo":efo,"rows":rows}; print(term,"pulled",len(rows))
json.dump(out,open("data/ot_panel.json","w")); print("SAVED")
