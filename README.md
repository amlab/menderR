# menderR

An R port of [MENDER](https://github.com/yuanzhiyuan/MENDER) v1.0 by
**Zhiyuan Yuan** (Yuan Z. et al., *MENDER: fast and scalable tissue structure
identification in spatial omics data*, Nature Communications 15, 2024,
[doi:10.1038/s41467-023-44367-9](https://doi.org/10.1038/s41467-023-44367-9)):
spatial domains (tissue structures) from cell coordinates and cell types.
The method is MENDER's; menderR reimplements it in R. If you use menderR,
please cite the original MENDER paper (`citation("menderR")`).

**Identical features, equivalent (not bit-identical) clustering.** The
multi-scale neighbourhood representation equals MENDER's bit for bit; the
clustering follows scanpy and leidenalg as MENDER calls them and gives the same
kind of domains, but not the same partition (see *Differences*).

## Installation

From GitHub:

```r
install.packages("remotes")
remotes::install_github("amlab/menderR")
install.packages("leidenbase")   # recommended: the Leiden of MENDER
```

While the repository is private, installation needs a GitHub token with
access to it: `Sys.setenv(GITHUB_PAT = "<token>")` before `install_github()`
(or `usethis::create_github_token()` + `gitcreds::gitcreds_set()`).

From a local copy of the source:

```r
install.packages("path/to/menderR", repos = NULL, type = "source")
```

Dependencies: dbscan, igraph (>= 2.1.0), Matrix, RcppHNSW, uwot (>= 0.2.0).
Install **leidenbase** too: it is the Leiden of MENDER
(`RBConfigurationVertexPartition`); without it igraph's modularity Leiden is
used, with a warning.

## Example

```r
library(menderR)
set.seed(1)
n <- 2000
xy <- cbind(runif(n, 0, 500), runif(n, 0, 500))
ct <- ifelse(xy[, 2] > 250, sample(c("A", "B", "C"), n, TRUE, c(0.8, 0.1, 0.1)),
             sample(c("A", "B", "C"), n, TRUE, c(0.1, 0.45, 0.45)))
res <- menderRun(xy, ct, target_k = 2, nn_mode = "radius", nn_para = 15, n_scales = 6)
table(res$membership, xy[, 2] > 250)
res$resolution
```

`batch` (one value per cell) keeps neighbourhoods within samples. The steps
are available on their own. menderR is a reimplementation in R; it does not
call Python. Equivalents of the functions of the original MENDER:

| MENDER (Python) | menderR |
|---|---|
| `MENDER(adata, batch_obs, ct_obs)`, `set_MENDER_para(...)`, `run_representation(group_norm)` | `menderRepresentation()` |
| `preprocess_adata_MENDER()` | `menderNormalize()`, `menderPca()`, `menderNeighbors()` |
| `run_clustering_normal(target_k)` | `menderClusterNormal(menderGraph(conn), target_k)` |
| `utils.res_search` | `menderResSearch()` |
| the whole pipeline | `menderRun()` |

Defaults are MENDER's (`menderDefaults`): `nn_mode = "k"`, `nn_para = 1`,
`count_rep = "s"`, `include_self = TRUE`, `n_scales = 15`, 50 components,
15 neighbours, seed 666.

## Differences from MENDER

- **PCA**: exact eigen decomposition of the covariance instead of ARPACK in
  float32 — the same components up to sign.
- **Neighbour graph**: `uwot::similarity_graph()` (the same UMAP fuzzy
  simplicial set as scanpy); exact neighbours below 8192 cells as scanpy, HNSW
  (RcppHNSW) above, where scanpy uses pynndescent.
- **Leiden**: leidenbase (the C++ library of leidenalg),
  `RBConfigurationVertexPartition` on the directed graph with weights, seed 666,
  iterated until no improvement (`n_iterations = -1`) — but another random
  number stream than Python.
- **Not ported**: `nn_mode = "ring"` (Visium grid) and `run_clustering_mclust`
  (broken in MENDER v1.0).
- **Extension**: cells whose cell type is `NA` are not counted as neighbours
  (they still get a representation and a domain).

## Validation

Against MENDER v1.0 (scanpy 1.9.3, squidpy 1.2.3), radius mode:

| Data set | Cells | Features | Domains | ARI R vs MENDER | Time R / MENDER |
|---|---|---|---|---|---|
| Synthetic layered skin | 38 600 | bit-identical | 3 / 3 | 0.765 | 29 s / 280 s |
| spatial_skin (Xenium) | 14 350 | bit-identical | 8 / 8, same resolution 0.225 | 0.681 | 13 s / 168 s |

Scripts and the Python environment: `inst/validation`
(`system.file("validation", package = "menderR")` once installed).

## Licence

MIT. menderR (R port: Alexander Merleev) is a port of MENDER by Zhiyuan Yuan
(MIT, Copyright (c) 2023 yuanzhiyuan); both notices are in `LICENSE.md`.
Please cite the MENDER paper first (`citation("menderR")`):
Yuan Z. et al. (2024) Nat Commun 15. doi:10.1038/s41467-023-44367-9.
