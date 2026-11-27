import requests
URL="https://api.platform.opentargets.org/api/v4/graphql"
q='''query { __type(name:"Disease") { fields { name args { name } } } }'''
r=requests.post(URL,json={"query":q},timeout=60).json()
f=[x for x in r["data"]["__type"]["fields"] if x["name"]=="evidences"][0]
print("evidences args:",f["args"])
q2='''query { __type(name:"Evidences") { fields { name type { kind name ofType { name kind } } } } }'''
r2=requests.post(URL,json={"query":q2},timeout=60).json()
print("Evidences type fields:",[(x["name"],x["type"].get("name") or (x["type"].get("ofType") or {}).get("name")) for x in r2["data"]["__type"]["fields"]])
