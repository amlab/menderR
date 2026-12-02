test_that("res_search steps as MENDER utils.res_search (stub Leiden: floor(40 * res) domains)", {
  stub <- function(g, resolution, seed) rep(seq_len(floor(resolution * 40 + 1e-9)), length.out = 100)
  search <- menderResSearch
  env <- new.env(parent = asNamespace("menderR"))
  env$menderLeiden <- stub
  environment(search) <- env
  found <- search(NULL, target_k = 7)
  # 0.1 -> 4 domains, 0.15 -> 6, 0.2 -> 8 (overshoot: step halved), 0.175 -> 7.
  expect_equal(found$resolution, 0.175)
  expect_equal(vapply(found$tried, `[[`, numeric(1), "resolution"), c(0.1, 0.15, 0.2, 0.175))
  expect_identical(vapply(found$tried, `[[`, integer(1), "domains"), c(4L, 6L, 8L, 7L))
})

test_that("resolution 0 gives the connected components; membership by decreasing size", {
  g <- menderGraph(Matrix::sparseMatrix(i = c(1, 2, 3, 4), j = c(2, 1, 4, 3), x = 1, dims = c(5, 5)))
  expect_identical(menderLeiden(g, 0), c(1L, 1L, 2L, 2L, 3L))
  expect_equal(igraph::ecount(g$graph), 4)
  expect_true(igraph::is_directed(g$graph))
  expect_error(menderClusterNormal(g, 0), "not be 0")
})

test_that("menderClusterNormal with a negative target_k uses that resolution", {
  skip_if_not_installed("leidenbase")
  set.seed(6)
  x <- rbind(matrix(stats::rnorm(200, 0), 100), matrix(stats::rnorm(200, 8), 100))
  g <- menderGraph(menderNeighbors(x, n_neighbors = 10))
  cl <- menderClusterNormal(g, -0.5)
  expect_identical(cl$resolution, 0.5)
  expect_length(cl$tried, 0)
  expect_length(cl$membership, 200L)
})

test_that("menderRun finds two layers", {
  skip_if_not_installed("leidenbase")
  set.seed(1)
  n <- 1000
  xy <- cbind(stats::runif(n, 0, 300), stats::runif(n, 0, 300))
  top <- xy[, 2] > 150
  ct <- ifelse(top, sample(c("A", "B"), n, TRUE, c(0.9, 0.1)), sample(c("A", "B"), n, TRUE, c(0.1, 0.9)))
  res <- menderRun(xy, ct, target_k = 2, nn_mode = "radius", nn_para = 15, n_scales = 3)
  expect_named(res, c("membership", "resolution", "tried", "representation", "pca"))
  expect_identical(sort(unique(res$membership)), 1:2)
  agree <- max(mean(res$membership == ifelse(top, 1L, 2L)), mean(res$membership == ifelse(top, 2L, 1L)))
  expect_gt(agree, 0.9)
  expect_equal(dim(res$representation$X), c(n, 6))
})
