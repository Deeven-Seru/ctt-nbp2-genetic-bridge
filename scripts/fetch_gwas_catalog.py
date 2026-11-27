import requests, json, time
from concurrent.futures import ThreadPoolExecutor, as_completed
BASE="https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
S=requests.Session()
def get_page(args):
    efo,page=args
    for a in range(4):
        try:
            j=S.get(BASE,params={"efo_id":efo,"page":page},timeout=60).json()
            return efo,page,j.get("_embedded",{}).get("associations",[])
        except Exception: time.sleep(1+a)
    return efo,page,[]
tasks=[(efo,p) for efo,np in [("MONDO_0005148",483),("MONDO_0002009",224)] for p in range(np)]
out={"T2D":[],"MDD":[]}
with ThreadPoolExecutor(max_workers=10) as ex:
    futs=[ex.submit(get_page,t) for t in tasks]
    for i,f in enumerate(as_completed(futs)):
        efo,page,rows=f.result(); out["T2D" if efo=="MONDO_0005148" else "MDD"].extend(rows)
        if (i+1)%100==0: print(i+1,"pages done")
json.dump(out,open("data/gwas_catalog_external.json","w"))
print("saved T2D",len(out["T2D"]),"MDD",len(out["MDD"]))
