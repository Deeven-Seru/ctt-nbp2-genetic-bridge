import json,pandas as pd
D=json.load(open("data/ot_associations.json"))
cands=["CTTNBP2","SLC39A8","MAML3","FHIT","VPS13C","TCF4","LIPC","JAZF1","OLFM4","NEGR1","NLGN1"]
rows=[]
for g in cands:
    rec={"gene":g}
    for dis,obj in D.items():
        hit=[r for r in obj["rows"] if r["symbol"]==g]
        if hit:
            r=hit[0]; ga=r["dts"].get("genetic_association",0); gl=r["dts"].get("genetic_literature",0)
            rec[dis[:14]]=f"{ga:.2f}/{gl:.2f}"
        else: rec[dis[:14]]="-"
    rows.append(rec)
df=pd.DataFrame(rows).set_index("gene")
print("genetic_association / genetic_literature")
print(df.to_string())
