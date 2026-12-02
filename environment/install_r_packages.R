# Installs the source-only R packages for the campaign. Idempotent. Set GITHUB_PAT to avoid GitHub API rate limits.
lib <- Sys.getenv("R_LIB_TARGET", .libPaths()[1]); dir.create(lib, showWarnings = FALSE, recursive = TRUE); .libPaths(c(lib, .libPaths()))
nc <- suppressWarnings(parallel::detectCores()); if (is.na(nc) || nc < 2) nc <- 2
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = as.integer(nc - 1))
need <- function(p) !requireNamespace(p, quietly = TRUE)
for (p in c("weights")) if (need(p)) install.packages(p, lib = lib)
# conda-forge can ship a newer header-only `assorthead` than the Bioconductor release expects, and BiocNeighbors
# then fails to compile (knncolle_kmknn API change). Put the release-matched assorthead first on the library path.
if (need("BiocNeighbors")) {
  BiocManager::install("assorthead", ask = FALSE, update = FALSE, force = TRUE, lib = lib)
  BiocManager::install("BiocNeighbors", ask = FALSE, update = FALSE, lib = lib)
}
bioc <- c("rhdf5", "SingleR", "UCell", "scuttle", "SummarizedExperiment")
miss <- bioc[sapply(bioc, need)]
if (length(miss)) BiocManager::install(miss, ask = FALSE, update = FALSE, lib = lib)
# Hard dependencies only (dependencies = NA): Suggests pull in packages that fail to build and are never used here.
# Each install is isolated so one failure cannot stop the rest; the status table below is the verdict.
gh <- c(STACAS = "carmonalab/STACAS", scGate = "carmonalab/scGate", ProjecTILs = "carmonalab/ProjecTILs")
for (p in names(gh)) if (need(p)) tryCatch(
  remotes::install_github(gh[[p]], upgrade = "never", dependencies = NA, lib = lib),
  error = function(e) message(sprintf("FAILED %s: %s", p, conditionMessage(e))))
all_pk <- c("Seurat", "weights", "BiocNeighbors", bioc, names(gh))
st <- vapply(all_pk, function(p) if (need(p)) "MISSING" else as.character(packageVersion(p)), "")
for (p in all_pk) cat(sprintf("%-22s %s\n", p, st[[p]]))
if (any(st == "MISSING")) quit(status = 1)
