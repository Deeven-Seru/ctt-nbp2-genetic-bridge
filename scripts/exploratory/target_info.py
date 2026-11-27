import json, requests
D=json.load(open("data/ot_associations.json"))
cands=["APOE","FHIT","JAZF1","NEGR1","SLC39A8","CTTNBP2","MAML3","VPS13C","OLFM4","NLGN1","LIPC"]
sym2eid={r["symbol"]:r["ensembl"] for obj in D.values() for r in obj["rows"]}
URL="https://api.platform.opentargets.org/api/v4/graphql"
Q='''query t($id:String!){
 target(ensemblId:$id){ approvedSymbol approvedName
  tractability{ label modality value }
  drugAndClinicalCandidates{ count rows{ maxClinicalStage drug{ name } } }
  baselineExpression{ tissue{ label } level value unit }
 } }'''
for g in cands:
    d=requests.post(URL,json={"query":Q,"variables":{"id":sym2eid[g]}},timeout=90).json()
    if "errors" in d: print(g,"ERR",d["errors"][0]["message"][:150]); continue
    t=d["data"]["target"]
    if not t: print(g,"no target"); continue
    tract=sorted({x["label"] for x in (t["tractability"] or []) if x["value"]})
    expr=sorted([(x["tissue"]["label"],x["level"]) for x in (t["baselineExpression"] or []) if x["tissue"]["label"] in ("Liver","Brain","Cortex","Hippocampus","Hypothalamus","Frontal cortex","Adipose tissue","Pancreas")])
    dc=t["drugAndClinicalCandidates"] or {}
    drugs=[(r["drug"]["name"],r["maxClinicalStage"]) for r in (dc.get("rows") or [])][:5]
    print(f"{g:9s} | {t['approvedName'][:38]:38s} | tract={tract} | drugs={dc.get('count')} {drugs} | expr={expr}")
