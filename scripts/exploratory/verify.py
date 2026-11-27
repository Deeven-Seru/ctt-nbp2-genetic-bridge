import requests, json
URL="https://api.platform.opentargets.org/api/v4/graphql"
# 1. baseline expression row type
q='''query { __type(name:"BaselineExpression"){ fields{ name type{ kind name ofType{ kind name ofType{name} } } } } }'''
r=requests.post(URL,json={"query":q},timeout=60).json()
for f in r["data"]["__type"]["fields"]: print(f["name"],f["type"])
q2='''query { __type(name:"BaselineExpressionRow"){ fields{ name } } }'''
r2=requests.post(URL,json={"query":q2},timeout=60).json()
print("rowtype:",[x["name"] for x in (r2["data"]["__type"] or {}).get("fields",[])])
