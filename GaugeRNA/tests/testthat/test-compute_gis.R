# Tests for compute_gis

test_that("compute_gis returns correct structure", {
  set.seed(42)
  n_genes <- 100
  n_samples <- 6
  expr_mat <- matrix(rnbinom(n_genes * n_samples, mu = 100, size = 10),
                     nrow = n_genes, ncol = n_samples)
  condition <- c(0, 0, 0, 1, 1, 1)

  result <- compute_gis(expr_mat, condition, n_perturbations = 5)

  expect_s3_class(result, "data.frame")
  expect_true("method" %in% colnames(result))
  expect_true("GIS" %in% colnames(result))
  expect_length(attr(result, "per_gene_gis"), 3)
  expect_equal(dim(attr(result, "ranks")$raw), c(100L, 5L))
})

test_that("compute_gis matches Definition 2 with shared additive shifts", {
  set.seed(42)
  n_genes <- 100
  n_samples <- 6
  expr_mat <- matrix(rnbinom(n_genes * n_samples, mu = 100, size = 10),
                     nrow = n_genes, ncol = n_samples)
  condition <- c(0, 0, 0, 1, 1, 1)

  result <- compute_gis(expr_mat, condition, n_perturbations = 5,
                        methods = c("raw", "gamma"))

  z <- log(expr_mat + 1)
  offsets <- attr(result, "offsets")
  ranks <- apply(offsets, 1, function(a) {
    shifted <- sweep(z, 2, a, "+")
    d <- rowMeans(shifted[, condition == 1]) - rowMeans(shifted[, condition == 0])
    rank(-abs(d), ties.method = "average")
  })
  genes <- attr(result, "genes")
  expect_equal(unname(attr(result, "ranks")$raw), unname(ranks[genes, ]))
  expect_equal(result$GIS, c(mean(apply(ranks, 1, sd)), 0))
  expect_equal(compute_gis(expr_mat, condition, 2, sigma = 0)$GIS, rep(0, 3))
})

test_that("compute_gis errors on invalid input", {
  expr_mat <- matrix(rnbinom(100 * 6, mu = 100, size = 10), nrow = 100, ncol = 6)
  condition <- c(0, 0, 0, 1, 1, 1)

  expect_error(compute_gis(expr_mat, condition[1:3]),
               "length\\(condition\\) must equal")
  expect_error(compute_gis(expr_mat, c(0, 0, 0, 1, 1, 2)),
               "condition must be a binary")
  expect_error(compute_gis(expr_mat, condition, n_perturbations = 0),
               "n_perturbations must be an integer of at least 2")
})

test_that("compute_gis handles different method specifications", {
  set.seed(42)
  n_genes <- 100
  n_samples <- 6
  expr_mat <- matrix(rnbinom(n_genes * n_samples, mu = 100, size = 10),
                     nrow = n_genes, ncol = n_samples)
  condition <- c(0, 0, 0, 1, 1, 1)

  # Single method
  result1 <- compute_gis(expr_mat, condition, n_perturbations = 3,
                         methods = "raw")
  expect_equal(nrow(result1), 1)

  # All methods
  result2 <- compute_gis(expr_mat, condition, n_perturbations = 3,
                         methods = c("raw", "gamma", "deseq2"))
  expect_equal(nrow(result2), 3)
})