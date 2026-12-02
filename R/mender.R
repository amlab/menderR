# MENDER in R: a port to R of MENDER v1.0 by Zhiyuan Yuan
# (https://github.com/yuanzhiyuan/MENDER, MIT licence; Yuan Z. et al.,
# "MENDER: fast and scalable tissue structure identification in spatial omics
# data", Nat Commun 15, 2024, doi:10.1038/s41467-023-44367-9). The method is
# MENDER's; this file reimplements it in R. See menderR-package.R for what is
# identical to MENDER, what is equivalent and what is not ported.

#' MENDER default parameters
#'
#' The defaults of MENDER v1.0 (`set_MENDER_para`, `preprocess_adata_MENDER`,
#' `random_seed`) used by the functions of this package.
#'
#' @format A named list:
#' \describe{
#'   \item{nn_mode}{`"k"`: neighbourhoods by k nearest neighbours.}
#'   \item{nn_para}{`1`: radius unit or the number of neighbours of the first scale.}
#'   \item{count_rep}{`"s"`: counts per scale minus the previous scale.}
#'   \item{include_self}{`TRUE`: the cell counts itself.}
#'   \item{n_scales}{`15`: number of scales.}
#'   \item{n_comps}{`50`: principal components.}
#'   \item{n_neighbors}{`15`: neighbours of the UMAP graph (with the cell itself).}
#'   \item{random_seed}{`666`: seed of the graph and of Leiden.}
#' }
#' @export
menderDefaults <- list(nn_mode = "k", nn_para = 1, count_rep = "s", include_self = TRUE, n_scales = 15L,
                       n_comps = 50L, n_neighbors = 15L, random_seed = 666L)

#' Multi-scale cell type neighbourhood representation
#'
#' The MENDER representation (`MENDER(...)`, `set_MENDER_para(...)`,
#' `run_representation(...)`): for every cell and every scale, the number of
#' cells of each type in its neighbourhood, computed per batch as squidpy
#' `spatial_neighbors` and MENDER compute it. The counts are identical to
#' MENDER's.
#'
#' Radius mode: scale `j` (0-based) is the disc of radius
#' `nn_para * (j + 1)`. K mode: scale `j` counts the cells that have the cell
#' among their `nn_para + j` nearest neighbours (squidpy's matrix read by rows,
#' as MENDER does). With `include_self` the cell counts itself. Cells whose
#' `ct` is `NA` are not counted as neighbours (an extension; MENDER has no
#' missing types) but still get a representation.
#'
#' @param coords Numeric matrix (or data frame) of x and y coordinates, one
#'   row per cell.
#' @param ct Cell types, one per cell: a factor (its levels are the
#'   categories) or a character vector (categories sorted as Python sorts
#'   them, i.e. in the C locale). `NA` allowed.
#' @param batch Batch (sample) of each cell, or `NULL` for one batch.
#'   Neighbourhoods do not cross batches.
#' @param nn_mode `"radius"` or `"k"` (`"ring"` is not ported).
#' @param nn_para Radius unit (radius mode) or number of neighbours of the
#'   first scale (k mode).
#' @param count_rep `"s"`: the counts of a scale minus those of the previous
#'   scale; `"a"`: the counts of the whole neighbourhood.
#' @param include_self Whether a cell counts itself.
#' @param n_scales Number of scales.
#' @param group_norm Divide the counts of each scale by their sum (radius mode
#'   only; MENDER ignores it in k mode).
#' @param chunk Query cells per block in radius mode (memory).
#' @param log Function called with progress messages.
#' @return A list: `X`, matrix cells x (types * scales) with columns
#'   `ct<i>scale<j>` (type-major, as MENDER `generate_ct_representation`;
#'   integer unless `group_norm`); `types`, the categories; `total`, the
#'   counted neighbours in the largest neighbourhood of each cell.
#' @examples
#' set.seed(1)
#' xy <- cbind(runif(300, 0, 100), runif(300, 0, 100))
#' ct <- sample(c("A", "B", "C"), 300, TRUE)
#' r <- menderRepresentation(xy, ct, nn_mode = "radius", nn_para = 10, n_scales = 3)
#' head(r$X)
#' @export
menderRepresentation <- function(coords, ct, batch = NULL, nn_mode = menderDefaults$nn_mode,
                                 nn_para = menderDefaults$nn_para, count_rep = menderDefaults$count_rep,
                                 include_self = menderDefaults$include_self, n_scales = menderDefaults$n_scales,
                                 group_norm = FALSE, chunk = 50000L, log = function(text) NULL) {
  if (!nn_mode %in% c("radius", "k")) stop("nn_mode must be radius or k (ring is not ported).", call. = FALSE)
  if (!count_rep %in% c("s", "a")) stop("count_rep must be s or a.", call. = FALSE)
  coords <- as.matrix(coords)
  n <- nrow(coords)
  if (!is.factor(ct)) ct <- factor(ct, levels = sort(unique(stats::na.omit(as.character(ct))), method = "radix"))
  types <- levels(ct)
  nT <- length(types)
  nS <- as.integer(n_scales)
  typeIdx <- as.integer(ct)
  if (is.null(batch)) batch <- rep("1", n)
  X <- matrix(0L, n, nT * nS, dimnames = list(NULL, paste0("ct", rep(seq_len(nT) - 1L, each = nS), "scale",
                                                            rep(seq_len(nS) - 1L, nT))))
  # counts[i, (t - 1) * nS + s]: cells of type t in neighbourhood s of cell i
  # (the whole neighbourhood: radius nn_para * s, or nn_para + s - 1 neighbours).
  for (b in unique(batch)) {
    rows <- which(batch == b)
    if (nn_mode == "radius") {
      ref <- rows[!is.na(typeIdx[rows])]
      if (length(ref) == 0) next
      refXY <- coords[ref, , drop = FALSE]
      refType <- typeIdx[ref]
      for (st in seq(1L, length(rows), by = chunk)) {
        q <- rows[st:min(st + chunk - 1L, length(rows))]
        nn <- dbscan::frNN(refXY, eps = nn_para * nS, query = coords[q, , drop = FALSE], sort = FALSE)
        len <- lengths(nn$id)
        qi <- rep.int(seq_along(q), len)
        ids <- unlist(nn$id, use.names = FALSE)
        ring <- as.integer(ceiling(unlist(nn$dist, use.names = FALSE) / nn_para - 1e-9))
        rm(nn)
        ring[ring < 1L] <- 1L
        keep <- ring <= nS
        key <- (qi[keep] - 1) * nT * nS + (refType[ids[keep]] - 1L) * nS + ring[keep]
        rm(qi, ids, ring, keep)
        X[q, ] <- matrix(tabulate(key, nbins = length(q) * nT * nS), ncol = nT * nS, byrow = TRUE)
      }
      # Annuli to whole discs.
      if (nS > 1) for (t in seq_len(nT)) {
        cols <- (t - 1L) * nS + seq_len(nS)
        for (s in 2:nS) X[rows, cols[s]] <- X[rows, cols[s]] + X[rows, cols[s - 1]]
      }
      # frNN of a query cell finds the cell itself: remove it without include_self.
      if (!include_self) {
        own <- rows[!is.na(typeIdx[rows])]
        for (s in seq_len(nS)) {
          idx <- cbind(own, (typeIdx[own] - 1L) * nS + s)
          X[idx] <- X[idx] - 1L
        }
      }
    } else {
      kMax <- as.integer(nn_para + nS - 1L)
      if (length(rows) <= kMax) stop("Batch ", b, " has too few cells for ", kMax, " neighbours.", call. = FALSE)
      knn <- dbscan::kNN(coords[rows, , drop = FALSE], k = kMax, sort = TRUE)$id
      srcType <- typeIdx[rows]
      for (s in seq_len(nS)) {
        k <- as.integer(nn_para + s - 1L)
        # squidpy: Adj[neighbour, cell] = 1, MENDER reads row i: the cells j
        # whose k nearest neighbours include i.
        to <- as.vector(knn[, seq_len(k), drop = FALSE])
        from <- rep.int(seq_along(rows), k)
        ok <- !is.na(srcType[from])
        key <- (to[ok] - 1) * nT + srcType[from[ok]]
        cnt <- matrix(tabulate(key, nbins = length(rows) * nT), ncol = nT, byrow = TRUE)
        if (include_self) {
          own <- which(!is.na(srcType))
          cnt[cbind(own, srcType[own])] <- cnt[cbind(own, srcType[own])] + 1L
        }
        X[rows, (seq_len(nT) - 1L) * nS + s] <- cnt
      }
    }
    log(sprintf("MENDER representation of %s: %d cells", b, length(rows)))
  }
  total <- as.numeric(rowSums(X[, (seq_len(nT) - 1L) * nS + nS, drop = FALSE]))
  if (count_rep == "s" && nS > 1) {
    for (t in seq_len(nT)) {
      cols <- (t - 1L) * nS + seq_len(nS)
      for (s in nS:2) X[, cols[s]] <- X[, cols[s]] - X[, cols[s - 1]]
    }
  }
  # group_norm (MENDER: ring and radius modes only; k mode ignores it).
  if (group_norm && nn_mode == "radius") {
    X <- X * 1.0
    for (s in seq_len(nS)) {
      cols <- (seq_len(nT) - 1L) * nS + s
      sums <- rowSums(X[, cols, drop = FALSE])
      X[, cols] <- X[, cols, drop = FALSE] / ifelse(sums > 0, sums, 1)
    }
  }
  list(X = X, types = types, total = total)
}

#' Total-count normalisation and log1p
#'
#' scanpy `normalize_total` (target: the median of the non-zero row totals)
#' followed by `log1p`, computed in blocks of rows.
#'
#' @param X Numeric matrix, cells x features (e.g. `menderRepresentation()$X`).
#' @param targetRows Rows whose totals define the target (all by default).
#' @param extraCols Number of additional zero columns appended to the result
#'   (for features added by the caller).
#' @param chunk Rows per block.
#' @return A list: `X`, the double matrix `log1p(X * target / rowSums(X))`
#'   (rows with a zero total stay zero); `target`, the target total.
#' @examples
#' m <- matrix(rpois(40, 3), 10)
#' menderNormalize(m)$target
#' @export
menderNormalize <- function(X, targetRows = NULL, extraCols = 0L, chunk = 100000L) {
  n <- nrow(X)
  totals <- numeric(n)
  starts <- seq(1L, n, by = chunk)
  for (st in starts) {
    r <- st:min(st + chunk - 1L, n)
    totals[r] <- rowSums(X[r, , drop = FALSE])
  }
  ref <- if (is.null(targetRows)) totals else totals[targetRows]
  target <- if (any(ref > 0)) stats::median(ref[ref > 0]) else 1
  out <- matrix(0, n, ncol(X) + extraCols)
  if (!is.null(colnames(X))) colnames(out) <- c(colnames(X), rep("", extraCols))
  for (st in starts) {
    r <- st:min(st + chunk - 1L, n)
    out[r, seq_len(ncol(X))] <- log1p(X[r, , drop = FALSE] * ifelse(totals[r] > 0, target / totals[r], 0))
  }
  list(X = out, target = target)
}

#' Principal components as scanpy computes them
#'
#' scanpy `pca`: `n_comps` components (at most `min(cells, features) - 1`),
#' centred, not scaled. Exact eigenvectors of the covariance matrix, summed in
#' blocks of rows without a copy of `X`; the signs make the largest loading of
#' each component positive. Equals [stats::prcomp()] up to sign.
#'
#' @param X Numeric matrix, cells x features.
#' @param n_comps Number of components.
#' @param fit Rows the components are fitted on (all by default); all rows
#'   are projected.
#' @param chunk Rows per block.
#' @return A list: `x`, the scores (cells x components); `rotation`, the
#'   loadings; `center`, the column means; `variance`, the variances of the
#'   components.
#' @examples
#' m <- matrix(rnorm(200), 40)
#' p <- menderPca(m, 3)
#' dim(p$x)
#' @export
menderPca <- function(X, n_comps = menderDefaults$n_comps, fit = NULL, chunk = 200000L) {
  rowsFit <- if (is.null(fit)) seq_len(nrow(X)) else fit
  n_comps <- as.integer(max(1L, min(n_comps, min(length(rowsFit), ncol(X)) - 1L)))
  p <- ncol(X)
  s <- numeric(p)
  cp <- matrix(0, p, p)
  for (st in seq(1L, length(rowsFit), by = chunk)) {
    r <- rowsFit[st:min(st + chunk - 1L, length(rowsFit))]
    xr <- X[r, , drop = FALSE]
    s <- s + colSums(xr)
    cp <- cp + crossprod(xr)
  }
  n <- length(rowsFit)
  center <- s / n
  e <- eigen((cp - n * tcrossprod(center)) / (n - 1), symmetric = TRUE)
  rotation <- e$vectors[, seq_len(n_comps), drop = FALSE]
  flip <- apply(rotation, 2, function(v) sign(v[which.max(abs(v))]))
  rotation <- sweep(rotation, 2, ifelse(flip == 0, 1, flip), "*")
  dimnames(rotation) <- list(colnames(X), paste0("PC", seq_len(n_comps)))
  x <- matrix(0, nrow(X), n_comps)
  shift <- as.numeric(center %*% rotation)
  for (st in seq(1L, nrow(X), by = chunk)) {
    r <- st:min(st + chunk - 1L, nrow(X))
    x[r, ] <- sweep(X[r, , drop = FALSE] %*% rotation, 2, shift)
  }
  list(x = x, rotation = rotation, center = center, variance = pmax(e$values[seq_len(n_comps)], 0))
}

#' UMAP neighbour graph as scanpy computes it
#'
#' scanpy `neighbors`: `n_neighbors` neighbours including the cell itself,
#' euclidean distance, UMAP connectivities (the fuzzy simplicial set), via
#' [uwot::similarity_graph()]. Exact neighbours below 8192 cells (as scanpy),
#' HNSW (RcppHNSW) above, where scanpy uses pynndescent.
#'
#' @param x Numeric matrix, cells x dimensions (e.g. `menderPca()$x`).
#' @param n_neighbors Number of neighbours (with the cell itself).
#' @param threads Number of threads.
#' @param seed Random seed.
#' @return A symmetric sparse matrix of connectivities (cells x cells).
#' @examples
#' g <- menderNeighbors(matrix(rnorm(200), 100), n_neighbors = 5)
#' dim(g)
#' @export
menderNeighbors <- function(x, n_neighbors = menderDefaults$n_neighbors, threads = 1L,
                            seed = menderDefaults$random_seed) {
  set.seed(seed)
  uwot::similarity_graph(x, n_neighbors = as.integer(min(n_neighbors, nrow(x) - 1L)), metric = "euclidean",
                         nn_method = if (nrow(x) < 8192) "fnn" else "hnsw",
                         set_op_mix_ratio = 1, local_connectivity = 1, n_threads = threads, verbose = FALSE)
}

#' Directed graph of the connectivities
#'
#' An igraph with an edge per non-zero off-diagonal entry, both directions,
#' as scanpy `get_igraph_from_adjacency(directed = TRUE)`, and its weights.
#'
#' @param conn Square sparse (or dense) matrix of connectivities, e.g. from
#'   [menderNeighbors()].
#' @return A list: `graph`, a directed igraph; `weights`, the edge weights;
#'   `n`, the number of vertices.
#' @examples
#' m <- Matrix::sparseMatrix(i = c(1, 2), j = c(2, 1), x = 0.5, dims = c(3, 3))
#' menderGraph(m)$weights
#' @export
menderGraph <- function(conn) {
  e <- Matrix::summary(methods::as(conn, "generalMatrix"))
  e <- e[e$i != e$j, , drop = FALSE]
  list(graph = igraph::make_graph(as.vector(rbind(e$i, e$j)), n = nrow(conn), directed = TRUE),
       weights = e$x, n = nrow(conn))
}

#' Leiden clustering as MENDER calls it
#'
#' scanpy `leiden` as MENDER calls it: `RBConfigurationVertexPartition`, the
#' given resolution, edge weights, seed 666, `n_iterations = -1` (iterations
#' until one brings no improvement), via the leidenbase package (the C++
#' library of leidenalg; another random number stream than Python). A
#' resolution of 0 or below gives the weakly connected components, as
#' leidenalg does with non-negative weights. Without leidenbase installed,
#' igraph Leiden with the modularity objective on the undirected graph is used
#' (not the same), with a warning.
#'
#' @param g A graph from [menderGraph()].
#' @param resolution Resolution parameter.
#' @param seed Random seed.
#' @param maxIter Maximum number of Leiden iterations.
#' @return Integer membership `1..K`, numbered by decreasing community size
#'   (as leidenalg numbers communities).
#' @examples
#' m <- Matrix::sparseMatrix(i = c(1, 2, 3, 4), j = c(2, 1, 4, 3), x = 1, dims = c(5, 5))
#' menderLeiden(menderGraph(m), 0)
#' @export
menderLeiden <- function(g, resolution, seed = menderDefaults$random_seed, maxIter = 50L) {
  if (resolution <= 0) {
    # res_search can step to 0 or below; leidenalg accepts it and, the
    # weights being non-negative, merges each connected component into one
    # community (leidenbase refuses such a resolution).
    membership <- as.integer(igraph::components(g$graph, mode = "weak")$membership)
  } else if (requireNamespace("leidenbase", quietly = TRUE)) {
    membership <- NULL
    quality <- NULL
    for (i in seq_len(maxIter)) {
      r <- leidenbase::leiden_find_partition(g$graph, partition_type = "RBConfigurationVertexPartition",
                                             initial_membership = membership, edge_weights = g$weights,
                                             seed = as.integer(seed), resolution_parameter = resolution, num_iter = 1)
      improved <- is.null(quality) || r$quality > quality + 1e-10 * max(1, abs(quality))
      membership <- r$membership
      quality <- r$quality
      if (!improved) break
    }
  } else {
    if (is.null(g$warned)) warning("leidenbase is not installed: igraph Leiden (modularity, undirected) is used.", call. = FALSE)
    ug <- igraph::as_undirected(igraph::set_edge_attr(g$graph, "weight", value = g$weights), mode = "collapse",
                                edge.attr.comb = list(weight = "mean"))
    set.seed(seed)
    membership <- as.integer(igraph::membership(igraph::cluster_leiden(ug, objective_function = "modularity",
                                                                       weights = igraph::E(ug)$weight,
                                                                       resolution = resolution, n_iterations = -1)))
  }
  sizes <- tabulate(membership)
  relabel <- integer(length(sizes))
  relabel[order(-sizes, seq_along(sizes))] <- seq_along(sizes)
  relabel[membership]
}

#' Resolution search of MENDER
#'
#' MENDER `utils.res_search`, step by step: from `res_start`, a step of
#' `res_step` towards `target_k` domains, the step halved when the number of
#' domains jumps over `target_k`; after `res_epochs + 2` tries the current
#' resolution is returned (the number of domains may then differ from
#' `target_k`).
#'
#' @param g A graph from [menderGraph()].
#' @param target_k Wanted number of domains.
#' @param res_start Initial resolution.
#' @param res_step Initial step.
#' @param res_epochs Number of steps before giving up.
#' @param seed Random seed of Leiden.
#' @param log Function called with progress messages.
#' @return A list: `resolution`, the resolution found; `tried`, a list of
#'   `list(resolution, domains)` for every Leiden run.
#' @export
menderResSearch <- function(g, target_k = 7L, res_start = 0.1, res_step = 0.05, res_epochs = 10L,
                            seed = menderDefaults$random_seed, log = function(text) NULL) {
  tried <- list()
  leiden <- function(res) {
    k <- length(unique(menderLeiden(g, res, seed)))
    tried[[length(tried) + 1L]] <<- list(resolution = res, domains = k)
    log(sprintf("Leiden resolution %.6g: %d domains", res, k))
    k
  }
  res <- res_start
  oldK <- leiden(res)
  run <- 0L
  while (oldK != target_k) {
    oldSign <- if (oldK < target_k) 1 else -1
    newK <- leiden(res + res_step * oldSign)
    if (newK == target_k) return(list(resolution = res + res_step * oldSign, tried = tried))
    newSign <- if (newK < target_k) 1 else -1
    if (newSign == oldSign) {
      res <- res + res_step * oldSign
      oldK <- newK
    } else {
      res_step <- res_step / 2
    }
    if (run > res_epochs) {
      log(sprintf("Exact resolution not found; resolution %.6g", res))
      return(list(resolution = res, tried = tried))
    }
    run <- run + 1L
  }
  list(resolution = res, tried = tried)
}

#' Clustering of MENDER (run_clustering_normal)
#'
#' MENDER `run_clustering_normal`: `target_k > 0` searches the resolution
#' with [menderResSearch()] and clusters with it; `target_k < 0` uses the
#' resolution `-target_k`.
#'
#' @param g A graph from [menderGraph()].
#' @param target_k Number of domains (positive) or minus the resolution
#'   (negative); not 0.
#' @param seed Random seed of Leiden.
#' @param log Function called with progress messages.
#' @return A list: `membership`, the domain of each cell (`1..K`, by
#'   decreasing size); `resolution`; `tried` (see [menderResSearch()]).
#' @export
menderClusterNormal <- function(g, target_k, seed = menderDefaults$random_seed, log = function(text) NULL) {
  if (target_k == 0) stop("target_k must not be 0.", call. = FALSE)
  if (target_k > 0) {
    found <- menderResSearch(g, target_k, seed = seed, log = log)
  } else {
    found <- list(resolution = -target_k, tried = list())
  }
  c(list(membership = menderLeiden(g, found$resolution, seed)), found)
}

#' Spatial domains with MENDER
#'
#' The whole MENDER: [menderRepresentation()], [menderNormalize()],
#' [menderPca()], [menderNeighbors()], [menderGraph()] and
#' [menderClusterNormal()], as `MENDER(...); set_MENDER_para(...);
#' run_representation_mp(); run_clustering_normal(target_k)` do in Python.
#'
#' @inheritParams menderRepresentation
#' @param target_k Number of domains (positive: the resolution is searched)
#'   or minus the Leiden resolution (negative).
#' @param random_seed Random seed of the graph and of Leiden.
#' @param threads Number of threads of the neighbour graph.
#' @return A list: `membership` (domain of each cell, `1..K` by decreasing
#'   size), `resolution`, `tried` (see [menderResSearch()]),
#'   `representation` (see [menderRepresentation()]) and `pca` (see
#'   [menderPca()]).
#' @examples
#' # Two layers of different composition.
#' set.seed(1)
#' n <- 600
#' xy <- cbind(runif(n, 0, 200), runif(n, 0, 200))
#' ct <- ifelse(xy[, 2] > 100, sample(c("A", "B"), n, TRUE, c(0.9, 0.1)),
#'              sample(c("A", "B"), n, TRUE, c(0.1, 0.9)))
#' res <- menderRun(xy, ct, target_k = 2, nn_mode = "radius", nn_para = 10, n_scales = 3)
#' table(res$membership, xy[, 2] > 100)
#' @export
menderRun <- function(coords, ct, batch = NULL, target_k = 7L, nn_mode = menderDefaults$nn_mode,
                      nn_para = menderDefaults$nn_para, count_rep = menderDefaults$count_rep,
                      include_self = menderDefaults$include_self, n_scales = menderDefaults$n_scales,
                      group_norm = FALSE, random_seed = menderDefaults$random_seed, threads = 1L,
                      log = function(text) NULL) {
  rep <- menderRepresentation(coords, ct, batch, nn_mode, nn_para, count_rep, include_self, n_scales,
                              group_norm, log = log)
  norm <- menderNormalize(rep$X)
  pca <- menderPca(norm$X)
  g <- menderGraph(menderNeighbors(pca$x, threads = threads, seed = random_seed))
  cl <- menderClusterNormal(g, target_k, random_seed, log)
  c(cl, list(representation = rep, pca = pca))
}
