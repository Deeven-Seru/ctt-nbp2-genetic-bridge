import requests
URL="https://api.platform.opentargets.org/api/v4/graphql"
query='''query { __type(name:"Disease") { fields { name args { name type { kind name ofType { name kind } } } } } }'''
r=requests.post(URL,json={"query":query},timeout=60).json()
for f in r["data"]["__type"]["fields"]:
    if f["name"]=="associatedTargets":
        print("associatedTargets args:", [(a["name"], (a["type"].get("name") or (a["type"].get("ofType") or {}).get("name"))) for a in f["args"]])
