import requests
URL="https://api.platform.opentargets.org/api/v4/graphql"
q='''query { __type(name:"Study"){ fields{ name type{ name kind ofType{name} } } } }'''
r=requests.post(URL,json={"query":q},timeout=60).json()
print("Study fields:",[(x["name"],x["type"].get("name") or (x["type"].get("ofType") or {}).get("name")) for x in r["data"]["__type"]["fields"]])
