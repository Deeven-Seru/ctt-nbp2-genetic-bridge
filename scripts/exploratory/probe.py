import requests, json
URL="https://api.platform.opentargets.org/api/v4/graphql"
def q(query, variables=None):
    r=requests.post(URL, json={"query":query,"variables":variables or {}}, timeout=60)
    return r.json()

print("META:", json.dumps(q("query { meta { apiVersion { isValid } dataVersion { year month } } }"))[:500])
for term in ["Alzheimer disease","type 2 diabetes mellitus","non-alcoholic fatty liver disease","major depressive disorder"]:
    res=q("query search($q:String!) { search(queryString:$q, entityNames:[\"disease\"]) { hits { id name entity } } }", {"q":term})
    print(term, "->", json.dumps(res.get("data",{}).get("search",{}).get("hits",[])[:5]))
