import requests, urllib.parse, time
BASE="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
def count(q):
    p={"query":q,"format":"json","pageSize":1,"resultType":"core"}
    try:
        j=requests.get(BASE,params=p,timeout=45).json()
        return j.get("hitCount"), (j.get("resultList",{}).get("result") or [{}])[0].get("title","")
    except Exception as e: return None,str(e)

pairs=[("CTTNBP2","type 2 diabetes"),("CTTNBP2","depression"),("CTTNBP2","Alzheimer"),
       ("VPS13C","type 2 diabetes"),("VPS13C","Parkinson"),("VPS13C","metabolic"),
       ("LIPC","Alzheimer"),("LIPC","type 2 diabetes"),("LIPC","fatty liver"),
       ("JAZF1","Alzheimer"),("MAML3","diabetes"),("MAML3","depression"),
       ("FHIT","diabetes"),("FHIT","depression"),("SLC39A8","Alzheimer"),("SLC39A8","diabetes")]
for g,d in pairs:
    q=f'"{g}" AND "{d}"'
    n,title=count(q)
    print(f"{g:9s} + {d:18s} -> {n} papers", f"| {title[:80]}" if n else "")
    time.sleep(0.3)
