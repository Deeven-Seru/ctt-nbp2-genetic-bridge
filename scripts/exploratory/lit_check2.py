import requests, time, json
BASE="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
def count(q):
    for a in range(5):
        try:
            r=requests.get(BASE,params={"query":q,"format":"json","pageSize":1},timeout=45)
            j=r.json()
            if "hitCount" in j: return j["hitCount"]
        except Exception: pass
        time.sleep(1.5)
    return "ERR"

pairs=[("CTTNBP2","type 2 diabetes"),("CTTNBP2","depression"),
       ("MAML3","type 2 diabetes"),("MAML3","depression"),("MAML3","Alzheimer"),
       ("FHIT","type 2 diabetes"),("FHIT","depression"),
       ("VPS13C","type 2 diabetes"),("VPS13C","Parkinson"),
       ("SLC39A8","type 2 diabetes"),("SLC39A8","Alzheimer"),
       ("NEGR1","type 2 diabetes"),("NEGR1","depression"),
       ("OLFM4","type 2 diabetes"),("OLFM4","depression"),
       ("LIPC","Alzheimer"),("JAZF1","Alzheimer")]
for g,d in pairs:
    q=f'TITLE_ABS:"{g}" AND TITLE_ABS:"{d}"'
    n=count(q)
    print(f"{g:9s} + {d:18s} -> {n}")
    time.sleep(0.4)
