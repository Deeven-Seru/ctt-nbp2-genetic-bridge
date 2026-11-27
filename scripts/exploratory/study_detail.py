import requests
URL="https://api.platform.opentargets.org/api/v4/graphql"
Q='''query s($id:String!){ study(studyId:$id){ id traitFromSource publicationFirstAuthor publicationDate publicationJournal pubmedId nCases nControls nSamples diseases{ id name } } }'''
for sid in ["GCST90624673","GCST006867","GCST009379","GCST007342","GCST90239706"]:
    d=requests.post(URL,json={"query":Q,"variables":{"id":sid}},timeout=60).json()
    if "errors" in d: print(sid,"ERR",d["errors"][0]["message"][:120]); continue
    s=d["data"]["study"]
    print(sid, "->", s["traitFromSource"] if s else None, "|", (s or {}).get("publicationFirstAuthor"), (s or {}).get("publicationDate"), "| n=", (s or {}).get("nSamples"), "| diseases=", [x["name"] for x in ((s or {}).get("diseases") or [])][:5])
