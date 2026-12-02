# Two samples of random cells; type "s" is missing (NA) and never counted.
cellsFixture <- function() {
  set.seed(5)
  n <- 600
  data.frame(x = stats::runif(n, 0, 200), y = stats::runif(n, 0, 200), sample = rep(c("A", "B"), each = n / 2),
             type = sample(c("t1", "t2", "s"), n, TRUE), stringsAsFactors = FALSE)
}

# Annulus counts by brute force: per cell, per type t1/t2 and ring 1..nS
# (distance in (r * (j - 1), r * j], the cell itself in ring 1).
bruteRadius <- function(cells, r, nS) {
  anat <- c("t1", "t2")
  t(vapply(seq_len(nrow(cells)), function(i) {
    same <- which(cells$sample == cells$sample[i] & cells$type %in% anat)
    d <- sqrt((cells$x[same] - cells$x[i])^2 + (cells$y[same] - cells$y[i])^2)
    ring <- pmax(1L, as.integer(ceiling(d / r - 1e-9)))
    as.vector(vapply(anat, function(t) tabulate(ring[cells$type[same] == t & ring <= nS], nS), integer(nS)))
  }, integer(2 * nS)))
}

test_that("radius mode: annulus and cumulative counts equal brute force, include_self TRUE and FALSE", {
  cells <- cellsFixture()
  xy <- cbind(cells$x, cells$y)
  ct <- ifelse(cells$type == "s", NA, cells$type)
  brute <- bruteRadius(cells, 20, 3L)
  ann <- menderRepresentation(xy, ct, cells$sample, nn_mode = "radius", nn_para = 20, count_rep = "s",
                              n_scales = 3, chunk = 77L)
  expect_identical(unname(ann$X), brute)
  expect_identical(ann$types, c("t1", "t2"))
  expect_equal(ann$total, as.numeric(rowSums(brute)))
  expect_identical(colnames(ann$X), c(paste0("ct0scale", 0:2), paste0("ct1scale", 0:2)))

  cum <- menderRepresentation(xy, ct, cells$sample, nn_mode = "radius", nn_para = 20, count_rep = "a",
                              n_scales = 3)$X
  expect_identical(unname(cum[, 3]), as.integer(rowSums(brute[, 1:3])))
  expect_identical(unname(cum[, 6]), as.integer(rowSums(brute[, 4:6])))

  noSelf <- menderRepresentation(xy, ct, cells$sample, nn_mode = "radius", nn_para = 20, count_rep = "s",
                                 include_self = FALSE, n_scales = 3)$X
  own <- which(!is.na(ct))
  selfRing <- brute
  idx <- cbind(own, (match(ct[own], c("t1", "t2")) - 1L) * 3L + 1L)
  selfRing[idx] <- selfRing[idx] - 1L
  expect_identical(unname(noSelf), selfRing)
  noSelfCum <- menderRepresentation(xy, ct, cells$sample, nn_mode = "radius", nn_para = 20, count_rep = "a",
                                    include_self = FALSE, n_scales = 3)$X
  expect_identical(unname(noSelfCum[, 3]) + as.integer(ct %in% "t1"), unname(cum[, 3]))
})

test_that("k mode counts reverse k nearest neighbours plus the cell itself; NA types not counted", {
  cells <- cellsFixture()
  xy <- cbind(cells$x, cells$y)
  ct <- ifelse(cells$type == "s", NA, cells$type)
  anat <- c("t1", "t2")
  bruteK <- function(k, self) {
    out <- matrix(0L, nrow(cells), 2)
    for (s in unique(cells$sample)) {
      rows <- which(cells$sample == s)
      D <- as.matrix(stats::dist(xy[rows, ]))
      diag(D) <- Inf
      for (j in seq_along(rows)) if (!is.na(ct[rows[j]])) {
        to <- rows[order(D[j, ])[seq_len(k)]]
        out[to, match(ct[rows[j]], anat)] <- out[to, match(ct[rows[j]], anat)] + 1L
      }
    }
    if (self) {
      own <- which(!is.na(ct))
      out[cbind(own, match(ct[own], anat))] <- out[cbind(own, match(ct[own], anat))] + 1L
    }
    out
  }
  rk <- menderRepresentation(xy, ct, cells$sample, nn_mode = "k", nn_para = 3, count_rep = "a", n_scales = 2)$X
  expect_identical(colnames(rk), c("ct0scale0", "ct0scale1", "ct1scale0", "ct1scale1"))
  expect_identical(unname(rk[, c(1, 3)]), bruteK(3, TRUE))
  expect_identical(unname(rk[, c(2, 4)]), bruteK(4, TRUE))
  rkS <- menderRepresentation(xy, ct, cells$sample, nn_mode = "k", nn_para = 3, count_rep = "s", n_scales = 2)$X
  expect_identical(unname(rkS[, c(2, 4)]), bruteK(4, TRUE) - bruteK(3, TRUE))
  rkNo <- menderRepresentation(xy, ct, cells$sample, nn_mode = "k", nn_para = 3, count_rep = "a", n_scales = 2,
                               include_self = FALSE)$X
  expect_identical(unname(rkNo[, c(2, 4)]), bruteK(4, FALSE))
})

test_that("categories: factor levels kept, characters sorted as Python (C locale); bad arguments refused", {
  xy <- cbind(c(0, 1, 2, 3), c(0, 0, 0, 0))
  r <- menderRepresentation(xy, c("b", "B", "a", "b"), nn_mode = "radius", nn_para = 1, n_scales = 1)
  expect_identical(r$types, c("B", "a", "b"))
  f <- menderRepresentation(xy, factor(c("b", "a", "a", "b"), levels = c("b", "a")), nn_mode = "radius",
                            nn_para = 1, n_scales = 1)
  expect_identical(f$types, c("b", "a"))
  expect_error(menderRepresentation(xy, c("a", "a", "b", "b"), nn_mode = "ring"), "ring")
  expect_error(menderRepresentation(xy, c("a", "a", "b", "b"), count_rep = "x"), "count_rep")
})

test_that("group_norm divides each scale by its sum in radius mode", {
  cells <- cellsFixture()
  xy <- cbind(cells$x, cells$y)
  raw <- menderRepresentation(xy, cells$type, cells$sample, nn_mode = "radius", nn_para = 20, n_scales = 2)$X
  gn <- menderRepresentation(xy, cells$type, cells$sample, nn_mode = "radius", nn_para = 20, n_scales = 2,
                             group_norm = TRUE)$X
  cols <- c(1, 3, 5)
  expected <- raw[, cols] / ifelse(rowSums(raw[, cols]) > 0, rowSums(raw[, cols]), 1)
  expect_equal(unname(gn[, cols]), unname(expected))
})
