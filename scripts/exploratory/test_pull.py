import requests, json
URL="https://api.platform.opentargets.org/api/v4/graphql"
query='''query disease($efoId:String!, $page:Pagination) {
 disease(efoId:$efoId){ id name associatedTargets(page:$page){
   count
   rows { score novelty target { id approvedSymbol } datatypeScores { id score } datasourceScores { id score } }
 } } }'''
for efo in ["MONDO_0004975","MONDO_0005148"]:
    r=requests.post(URL,json={"query":query,"variables":{"efoId":efo,"page":{"index":0,"size":5}}},timeout=60).json()
    if "errors" in r: print("ERR",r["errors"]); continue
    d=r["data"]["disease"]
    print("\n",efo,d["name"],"count:",d["associatedTargets"]["count"])
    for row in d["associatedTargets"]["rows"][:5]:
        print("  ",row["target"]["approvedSymbol"], round(row["score"],3), row["datatypeScores"])
