import requests, json
URL="https://api.platform.opentargets.org/api/v4/graphql"
query="""
query Introspect {
  __type(name: "Disease") {
    fields { name args { name type { kind name ofType { name } } } type { kind name ofType { name kind } } }
  }
}
"""
r=requests.post(URL,json={"query":query},timeout=60).json()
for f in r.get("data",{}).get("__type",{}).get("fields",[]):
    print(f["name"], "|", f["type"].get("name") or (f["type"].get("ofType") or {}).get("name"))
