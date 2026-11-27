import pandas as pd, requests, time
G=pd.read_csv("results/genetic_matrix.csv",index_col=0)
cands=["NEGR1","SLC39A8","ELAVL4","PTCH1","NLGN1","SH2B3","ADH1B","STK24","CTTNBP2","MAML3"]
G.columns=[c[:16] for c in G.columns]
print("=== genetic scores by disease ===")
print(G.loc[cands].round(2).to_string())
print("\n=== strict title/abstract literature counts ===")
BASE="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
def cnt(q):
    for _ in range(4):
        try:
            j=requests.get(BASE,params={"query":q,"format":"json","pageSize":1},timeout=40).json()
            if "hitCount" in j: return j["hitCount"]
        except Exception: pass
        time.sleep(1)
    return "ERR"
for g in cands:
    a=cnt(f'TITLE_ABS:"{g}" AND TITLE_ABS:"type 2 diabetes"')
    b=cnt(f'TITLE_ABS:"{g}" AND TITLE_ABS:"depression"')
    c=cnt(f'TITLE_ABS:"{g}" AND TITLE_ABS:"Alzheimer"')
    print(f"{g:9s} T2D={str(a):5s} MDD={str(b):5s} AD={str(c):5s}")
