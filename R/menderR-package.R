#' menderR: MENDER spatial domains in R
#'
#' An R port of MENDER v1.0 by Zhiyuan Yuan; the method is MENDER's, this
#' package reimplements it in R. Please cite the original paper
#' (`citation("menderR")`): Yuan Z. et al., "MENDER: fast and scalable tissue
#' structure identification in spatial omics data", Nature Communications 15,
#' 2024; <https://github.com/yuanzhiyuan/MENDER>, MIT licence) with scanpy
#' 1.9.3, squidpy 1.2.3 and leidenalg as MENDER calls them.
#'
#' This package is a reimplementation in R; it does not call Python.
#' Equivalents of the functions of the original MENDER (Python):
#'
#' | MENDER (Python) | menderR (R) |
#' |---|---|
#' | `MENDER(adata, batch_obs, ct_obs)` | [menderRepresentation()]`(coords, ct, batch, ...)` |
#' | `set_MENDER_para(nn_mode, nn_para, count_rep, include_self, n_scales)` | the same arguments of [menderRepresentation()] |
#' | `run_representation(group_norm)` | [menderRepresentation()]`(..., group_norm)` |
#' | `preprocess_adata_MENDER()` | [menderNormalize()] + [menderPca()] + [menderNeighbors()] |
#' | `run_clustering_normal(target_k)` | [menderClusterNormal()]`(graph, target_k)` |
#' | `utils.res_search` | [menderResSearch()] |
#'
#' [menderRun()] does all of it, as `MENDER(...); set_MENDER_para(...);
#' run_representation_mp(); run_clustering_normal(target_k)` do.
#'
#' **Identical to MENDER**: the representation (squidpy `spatial_neighbors`
#' per batch, `set_diag = include_self`; radius mode: neighbours within
#' `nn_para * (scale + 1)`; k mode: `nn_para + scale` neighbours, counted as
#' MENDER reads squidpy's matrix, i.e. the cells that have the cell among their
#' neighbours; `count_rep` `"s"` = this scale minus the previous one, `"a"` =
#' the whole neighbourhood; `group_norm` per scale; columns `ct<i>scale<j>` in
#' the order of the cell type categories), `normalize_total` (median of the
#' non-zero totals) and `log1p`, `res_search`.
#'
#' **Equivalent, not bit-identical**: PCA (exact eigen decomposition instead of
#' ARPACK in float32: the same components up to sign), the UMAP kNN graph
#' (`uwot::similarity_graph()`: the same fuzzy simplicial set; exact neighbours
#' below 8192 cells as scanpy, HNSW above instead of pynndescent), Leiden
#' (leidenbase, the C++ library of leidenalg: `RBConfigurationVertexPartition`
#' on the directed graph, weights, seed 666, iterated until no improvement as
#' `n_iterations = -1`; another random number stream than Python).
#'
#' **Not ported**: `nn_mode = "ring"` (Visium grid) and `run_clustering_mclust`
#' (broken in MENDER v1.0).
#'
#' **One extension**, without effect unless used: cells whose cell type is
#' `NA` are not counted as neighbours (they still get a representation and a
#' domain).
#'
#' @references Yuan Z. et al. (2024). MENDER: fast and scalable tissue
#'   structure identification in spatial omics data. *Nature Communications*
#'   15. \doi{10.1038/s41467-023-44367-9}
#' @importFrom RcppHNSW hnsw_build
#' @keywords internal
"_PACKAGE"
