import requests, json
URL="https://api.platform.opentargets.org/api/v4/graphql"
query="""
query Introspect {
  __type(name: "AssociatedTargets") { fields { name args { name type { kind name ofType { name kind } } } type { kind name ofType { name kind } } } }
  assoc: __type(name: "AssociatedTarget") { fields { name type { kind name ofType { name kind } } } }
  evi: __type(name: "Evidence") { fields { name type { kind name ofType { name kind } } } }
}
"""
r=requests.post(URL,json={"query":query},timeout=60).json()
for k,v in r.get("data",{}).items():
    print("\n##", k)
    for f in (v or {}).get("fields",[]):
        print(" ", f["name"], "|", f["type"].get("name") or (f["type"].get("ofType") or {}).get("name"), "| args:", [a["name"] for a in f.get("args",[])])
