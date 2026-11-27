# Data provenance

All inputs are public. No individual-level data are stored in this repository.

| File | Source | Notes |
|---|---|---|
| `ot_associations.json` | [Open Targets Genetics](https://genetics.opentargets.org/) | 55,125 primary associations across six diseases |
| `ot_panel.json` | Open Targets Genetics | 12-disease background panel |
| `CTTNBP2_crediblesets.json` | Open Targets Genetics | T2D and MDD credible sets at CTTNBP2 |
| `gwas_catalog_external.json` | [GWAS Catalog REST API](https://www.ebi.ac.uk/gwas/rest/api/) | 9,635 T2D and 4,461 MDD associations |
| `external_validation.json` | [GTEx v8 API](https://gtexportal.org/api/v2/) and FinnGen R12 | eQTL, fine-mapping and LD |
| `T2D_locus_region.tsv` | `GCST006867`, full summary statistics | 1,069 variants, chr7:117.15–117.85 Mb (GRCh37) |
| `MDD_GCST005902_region.tsv` | `GCST005902`, harmonised full summary statistics | 1,004 variants, chr7:117.6–118.1 Mb (GRCh38) |
| `gtex_*_CTTNBP2_eqtls.json` | GTEx v8 single-tissue eQTL API | 119 adipose and 656 fibroblast cis pairs |

## Large raw file not committed

`GCST006867_T2D_full.gz` (129 MB) exceeds GitHub's 100 MB file-size limit and is
excluded via `.gitignore`. To regenerate the locus extract:

```bash
curl -s -m 900 \
  'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006867/Xue_et_al_T2D_META_Nat_Commun_2018.gz' \
  -o data/GCST006867_T2D_full.gz

gzip -dc data/GCST006867_T2D_full.gz \
  | awk 'NR==1 || ($1==7 && $2>=117150000 && $2<=117850000)' \
  > data/T2D_locus_region.tsv
```

The MDD locus extract was produced from the harmonised `GCST005902` deposit:

```bash
curl -s -m 900 \
  'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005902/harmonised/29662059-GCST005902-EFO_0003761.h.tsv.gz' \
  | gzip -dc \
  | awk -F'\t' 'NR==1 || ($3==7 && $4>=117600000 && $4<=118100000)' \
  > data/MDD_GCST005902_region.tsv
```
