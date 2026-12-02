# Validation of menderR against the original MENDER

`mender_run.py` runs the original MENDER v1.0 (Python) on a table of cells and
writes its features and domains; `compare.R` runs `menderR::menderRun()` with
the same parameters and compares.

## Python environment

MENDER v1.0 (https://github.com/yuanzhiyuan/MENDER) with the versions it was
written for, in a conda environment (`mender_check`):

```bash
conda create -y -n mender_check python=3.10
conda activate mender_check
pip install "setuptools<81" numpy==1.22.2 scipy==1.10.1 scikit-learn==1.2.2 pandas==2.0.0 \
  anndata==0.9.1 xarray==0.21.0 scanpy==1.9.3 squidpy==1.2.3 shapely==2.0.1 seaborn==0.12.2 \
  leidenalg python-igraph
pip install --no-deps <path to the MENDER source>
```

`setuptools < 81` keeps `pkg_resources`, which llvmlite still imports.

## Running

`cells.csv` has the columns `Barcode, sample, x, y, type` (and optionally
`layer`, a ground truth); coordinates in micrometers.

```bash
python mender_run.py <out>/cells.csv <out> <n_scales> <nn_para> <target_k>
Rscript compare.R <out> <n_scales> <nn_para> <target_k>
```

`mender_run.py` keeps its code under `if __name__ == '__main__':`: without it
MENDER's multiprocessing starts processes endlessly on Windows. `compare.R`
needs data.table and mclust.

The synthetic data set (three 1000 x 2000 um samples of layered skin,
38 600 cells) is made by:

```r
library(data.table)
set.seed(13)
L <- function(n, y0, y1, types, prob)
  data.table(x = runif(n, 0, 1000), y = runif(n, y0, y1), type = sample(types, n, TRUE, prob))
cells <- rbindlist(lapply(1:3, function(k) {
  d <- rbind(cbind(L(5000, 1500, 2000, "K", 1), layer = "E"),
             cbind(L(3500, 800, 1500, c("Fib1", "Endo"), c(0.7, 0.3)), layer = "P"),
             cbind(L(3200, 0, 800, c("Fib2", "Adipo"), c(0.8, 0.2)), layer = "R"))
  if (k == 3) d <- rbind(d, cbind(L(3500, 800, 1500, "T", 1), layer = "P"))
  d[, `:=`(sample = paste0("S", k), Barcode = sprintf("D%05d-%d", .I, k))]
}))
fwrite(cells[, .(Barcode, sample, x, y, type, layer)], "cells.csv")
```

## Results (radius mode)

| Data set | Cells | Features | Domains (R / MENDER) | ARI R vs MENDER | Time R / MENDER |
|---|---|---|---|---|---|
| Synthetic layered skin (target_k 3) | 38 600 | bit-identical | 3 / 3 | 0.765 | 29 s / 280 s |
| spatial_skin, Xenium (target_k 8) | 14 350 | bit-identical | 8 / 8 (same resolution 0.225) | 0.681 | 13 s / 168 s |

The representation is identical to MENDER's bit for bit. The domains are
equivalent, not identical: PCA (exact eigen decomposition instead of ARPACK in
float32), the neighbour graph (HNSW instead of pynndescent above 8192 cells)
and Leiden (leidenbase, with another random number stream than leidenalg)
differ in their numerics, so the partitions agree up to the ARI above.
