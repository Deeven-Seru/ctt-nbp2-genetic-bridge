"""Collect all external validation data into local JSON files."""
import json, time
import requests

B_GTEX = "https://gtexportal.org/api/v2"
B_FG = "https://r12.finngen.fi/api"
S = requests.Session()

# 1. GTEx tissues and eQTLs for rs7807677 across all tissues
tissues = S.get(f"{B_GTEX}/dataset/tissueSiteDetail",
                params={"datasetId": "gtex_v8"}, timeout=90).json()["data"]
tissue_ids = [t["tissueSiteDetailId"] for t in tissues]
eqtl_hits = []
for t in tissue_ids:
    try:
        j = S.get(f"{B_GTEX}/association/singleTissueEqtl",
                  params={"variantId": "chr7_117862520_C_T_b38",
                          "tissueSiteDetailId": t, "datasetId": "gtex_v8"},
                  timeout=45).json()
        for x in j.get("data", []):
            if x.get("gencodeId", "").startswith("ENSG00000077063"):
                eqtl_hits.append({"tissue": t, "p": x.get("pValue"),
                                  "variant": x.get("variantId"), "gene": x.get("gencodeId")})
    except Exception:
        pass

# 2. GTEx fine-mapping (adipose subcutaneous)
fm = S.get(f"{B_GTEX}/association/fineMapping",
           params={"gencodeId": "ENSG00000077063.10",
                   "tissueSiteDetailId": "Adipose_Subcutaneous",
                   "datasetId": "gtex_v8"}, timeout=90).json()["data"]

# 3. GTEx LD between T2D lead and MDD/eQTL lead
ld = S.get(f"{B_GTEX}/dataset/ldByVariant",
           params={"variantId": "chr7_117870567_C_T_b38",
                   "datasetId": "gtex_v8"}, timeout=90).json()["data"]
ld_pairs = [{"pair": row[0], "r2": row[1]} for row in ld]

# 4. FinnGen phenos (find codes)
phenos = S.get(f"{B_FG}/phenos", timeout=120).json()

out = {
    "gtex_rs7807677_eqtl": eqtl_hits,
    "gtex_adipose_finemap": fm,
    "gtex_ld_t2d_lead": ld_pairs,
    "finngen_phenos": {p["phenocode"]: p["phenostring"] for p in phenos
                       if p["phenocode"] in ("T2D", "F5_DEPRESSIO", "F5_MOOD", "ANTIDEPRESSANTS")},
}
json.dump(out, open("data/external_validation.json", "w"), indent=2)
print("GTEx rs7807677 eQTL tissues:", len(eqtl_hits))
print("GTEx adipose fine-mapping variants:", len(fm))
print("GTEx LD rows:", len(ld_pairs))
print("FinnGen phenos:", out["finngen_phenos"])
