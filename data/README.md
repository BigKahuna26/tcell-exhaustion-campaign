# Data

Large data is **not** in this repository. It lives in a folder on the analysis machine, pointed to by
`$TCELL_DATA`, and is rebuilt from public sources by the scripts here. `manifest.csv` lists every
staged file with its size and md5; `python data/scripts/check_manifest.py` verifies a local copy.

## Januszyk et al. 2026 atlas tiers (Zenodo 10.5281/zenodo.23029384, CC0)
```bash
python data/scripts/fetch_zenodo_atlas.py $WORK/zenodo 8            # 27.5 GB human (+ small mouse files), md5-checked
python data/scripts/fetch_zenodo_atlas.py $WORK/zenodo 2 mouse_big  # 6.4 GB mouse counts + Harmony
cd $WORK/zenodo
cat tme_atlas_human_counts.h5.xz.part* | xz -T0 -d > tme_atlas_human_counts.h5   # 257.9 GB; md5 256e04b24352b995408fe0c608d1a169
xz -T0 -d -k tme_atlas_mouse_counts.h5.xz                                          # 65.1 GB;  md5 f1b5d293119c87927c70743d59bcb2a6
python data/scripts/build_januszyk_tiers.py --zenodo $WORK/zenodo --split data/januszyk_split_v1.csv --out $TCELL_DATA/januszyk2026 --pass lymphoid
python data/scripts/build_januszyk_tiers.py --zenodo $WORK/zenodo --split data/januszyk_split_v1.csv --out $TCELL_DATA/januszyk2026 --pass tme
python data/scripts/build_januszyk_mouse_lymphoid.py --zenodo $WORK/zenodo --out $TCELL_DATA/januszyk2026
```
Needs ~350 GB free disk transiently; the decompressed matrices can be deleted afterwards. On an
18-core laptop with NVMe the whole build took about 1.5 h (download ~25 min at ~20 MB/s,
decompression 6 min, extraction ~25 min per pass).

| tier | file | cells x genes |
|---|---|---|
| full | `full/januszyk_human_lymphoid_full.h5ad` | 1,582,907 x 19,923 |
| full | `full/januszyk_human_tme_nonlymphoid_full.h5ad` | 1,533,419 x 19,923 |
| intermediate | `intermediate/januszyk_human_cd8_intermediate.h5ad` | 487,368 x 19,923 |
| small | `small/januszyk_human_lymphoid_small.h5ad` | 23,837 x 19,923 (development studies only) |
| mouse | `mouse/januszyk_mouse_lymphoid_full.h5ad` | 332,179 x 21,523 |
| metadata | `metadata/tme_atlas_human_metadata.csv.gz` | 12,855,771 cells (all lineages) |

## The frozen development / validation split
`januszyk_split_v1.csv` assigns every study a role (seed 20261207): three whole cancer types are
held out (CCA, Prostate, cSCC); within the remaining cancers with >= 3 studies, 20% of studies
(at least one) are held out; any study touching a held-out component is held out entirely, so no
study is in both roles. 140 development / 50 validation studies; CD8 cells: 354,533 development,
103,874 held-out-study, 28,961 held-out-cancer. sha256 in `januszyk_split_v1.sha256.txt`.
Donor-level hold-out inside studies is not possible from the deposited metadata (no patient ids);
the external benchmark cohorts provide fully held-out donors.

## Benchmarks and literature
See `benchmarks/benchmark_manifest.csv` and `literature/literature_manifest.csv`. Paper PDFs are
NOT redistributed (licences vary); fetch them by DOI into `$TCELL_DATA/literature/pdfs/`.
