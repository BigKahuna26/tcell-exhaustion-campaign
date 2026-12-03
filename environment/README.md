# Environments

| env | file | used for |
|---|---|---|
| `tcell-campaign` | `python.yml` | harness CLI, scorer, scanpy/scVI/decoupler/CellTypist work. **The scorer must run here** (it is bit-stable across scikit-learn 1.7-1.9, but pin anyway). |
| `tcell-campaign-r` | `r.yml` + `install_r_packages.R` | ProjecTILs, SingleR, Seurat, and the authors' `subpopulationEnrichment.R` |

```bash
mamba env create -f environment/python.yml
mamba env create -f environment/r.yml && conda activate tcell-campaign-r && Rscript environment/install_r_packages.R
python harness/selftest.py                                   # expect 52/52
python data/scripts/check_manifest.py --fast                 # data folder present and complete
```
R install notes (tested on macOS arm64, R 4.5.3, Bioconductor 3.22, 26 Nov 2026): every compiled dependency comes
from conda (source builds of BiocParallel fail with clang >= 19; nloptr needs CMake). `install_r_packages.R` then
installs weights 1.1.2, BiocNeighbors 2.4.0, SingleR 2.12.0, UCell 2.14.0, STACAS 2.4.1, scGate 1.7.2 and ProjecTILs
3.7.0. It first installs the release-matched header-only `assorthead` (1.4.0), because conda-forge ships a newer
one (1.6.4) that BiocNeighbors 2.4.0 does not compile against; bioconda has no osx-arm64 SingleR. The script attempts
every package, prints a status table, and exits non-zero if anything is MISSING. Set `R_LIB_TARGET` to install
into a separate library.

Foundation models (Geneformer, scGPT, UCE) are not in these environments: each needs its own pinned stack and
weights, and most expect a GPU. Task s2-06 installs what it uses into a separate env and reports cost honestly.

Apple Silicon note: conda-forge torch here has no MPS backend, so scVI trains on CPU (minutes for 50k cells, hours
for 500k). Prefer the intermediate tier for model training.

Reading h5ad from R: `environment/read_h5ad.R` reads `X` (CSR), `obs` and `var` with rhdf5 into a Seurat object
without a Python bridge.
