# menderR vs original MENDER on <out>/cells.csv and the MENDER outputs in <out>
# (written by mender_run.py with the same arguments).
# Usage: Rscript compare.R <out dir> <n_scales> <nn_para> <target_k>
# Needs data.table and mclust.
suppressPackageStartupMessages({
  library(data.table)
  library(menderR)
})
a <- commandArgs(TRUE); out <- a[1]; nS <- as.integer(a[2]); sc <- as.numeric(a[3]); k <- as.integer(a[4])
cells <- fread(file.path(out, "cells.csv"), colClasses = list(character = "Barcode"))
t0 <- Sys.time(); m0 <- gc(reset = TRUE)
res <- menderRun(as.matrix(cells[, .(x, y)]), cells$type, cells$sample, target_k = k, nn_mode = "radius", nn_para = sc,
                 n_scales = nS, threads = 4L, log = function(t) cat(t, "\n"))
m1 <- gc()
cat("R seconds:", round(difftime(Sys.time(), t0, units = "secs"), 1), "max memory MB:", round(sum(m1[, 6])), "\n")
cat("R resolution:", res$resolution, "\n")
mf <- fread(file.path(out, "mender_features.csv"), colClasses = list(character = "Barcode"))
mf <- mf[match(cells$Barcode, Barcode)]
mm <- as.matrix(mf[, -1])
X <- res$representation$X
cat("columns identical:", identical(colnames(mm), colnames(X)), "\n")
cat("features identical:", identical(dim(mm), dim(X)) && all(mm == X), "; max abs diff:", max(abs(mm - X)), "\n")
md <- fread(file.path(out, "domains_mender.csv"), colClasses = list(character = "Barcode"))
md <- md[match(cells$Barcode, Barcode)]
cat("domains R:", length(unique(res$membership)), "MENDER:", length(unique(md$domain)),
    "ARI:", round(mclust::adjustedRandIndex(res$membership, md$domain), 3), "\n")
print(table(R = res$membership, MENDER = md$domain))
if ("layer" %in% names(cells))
  cat("ARI vs layers: R", round(mclust::adjustedRandIndex(res$membership, cells$layer), 3), "MENDER",
      round(mclust::adjustedRandIndex(md$domain, cells$layer), 3), "\n")
fwrite(data.table(Barcode = cells$Barcode, domain = res$membership), file.path(out, "domains_r.csv"))
