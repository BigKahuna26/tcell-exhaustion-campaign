# Minimal h5ad -> Seurat reader using rhdf5 only (no reticulate/basilisk). Handles CSR or CSC X, categorical obs.
# usage: source("environment/read_h5ad.R"); so <- read_h5ad_seurat("file.h5ad", max_cells = Inf)
suppressPackageStartupMessages({library(rhdf5); library(Matrix); library(Seurat)})
.read_col <- function(f, path) {
  g <- h5readAttributes(f, path)
  if (!is.null(g[["encoding-type"]]) && g[["encoding-type"]] == "categorical") {
    codes <- h5read(f, paste0(path, "/codes")); cats <- h5read(f, paste0(path, "/categories"))
    out <- rep(NA_character_, length(codes)); ok <- codes >= 0; out[ok] <- cats[codes[ok] + 1]; return(out)
  }
  h5read(f, path)
}
read_h5ad_seurat <- function(file, max_cells = Inf) {
  idx_name <- h5readAttributes(file, "obs")[["_index"]]; vidx <- h5readAttributes(file, "var")[["_index"]]
  cells <- h5read(file, paste0("obs/", idx_name)); genes <- h5read(file, paste0("var/", vidx))
  xa <- h5readAttributes(file, "X"); shp <- xa$shape
  data <- h5read(file, "X/data"); ind <- h5read(file, "X/indices"); ptr <- h5read(file, "X/indptr")
  if (xa[["encoding-type"]] == "csr_matrix") {
    m <- sparseMatrix(j = ind + 1, p = as.numeric(ptr), x = as.numeric(data), dims = c(shp[2], shp[1]))  # genes x cells
  } else {
    m <- sparseMatrix(i = ind + 1, p = as.numeric(ptr), x = as.numeric(data), dims = c(shp[2], shp[1]))
  }
  dimnames(m) <- list(make.unique(genes), cells)
  cols <- setdiff(h5ls(file, recursive = FALSE)$name, character(0))
  obs_cols <- setdiff(h5ls(file)[h5ls(file)$group == "/obs", "name"], c(idx_name, "__categories"))
  md <- data.frame(row.names = cells)
  for (cn in obs_cols) md[[cn]] <- tryCatch(.read_col(file, paste0("obs/", cn)), error = function(e) NA)
  if (is.finite(max_cells) && ncol(m) > max_cells) { keep <- sort(sample(ncol(m), max_cells)); m <- m[, keep]; md <- md[keep, , drop = FALSE] }
  CreateSeuratObject(counts = m, meta.data = md)
}
