#' Compute the Gauge Instability Score in Definition 2
#'
#' Select genes by unperturbed log-count SD, then apply the same sample-wise
#' additive Gaussian shifts to the log-count matrix for every method. Rank
#' absolute statistics on the selected genes within each draw (average ties).
#' GIS is the mean of the per-gene sample standard deviations of those ranks.
#'
#' @param expr_mat Finite, nonnegative count matrix (genes by samples).
#' @param condition Binary vector (0 and 1) with at least two samples per group.
#'   Contrasts are group 1 minus group 0.
#' @param n_perturbations Integer number of draws (at least two); default 20.
#' @param sigma Standard deviation of the additive log-space shifts; default 1.
#' @param methods Workflows to evaluate: raw, gamma, deseq2, edger, uq, ruvg,
#'   or edaseq. The deseq2 workflow uses the median-of-ratios statistic in
#'   manuscript Table 1.
#' @param n_genes Number of genes to rank; default 300, capped by matrix size.
#' @param ercc_counts ERCC control count matrix for ruvg, in the same sample
#'   order as expr_mat. If sample names are supplied on both matrices, the
#'   controls are matched by name and any extra control columns are ignored.
#' @return A data frame with method and GIS (in rank positions).
#'   Attributes include the draw count, selected gene indices (\code{genes}),
#'   the applied \code{offsets} (draws by samples), and named lists of
#'   \code{ranks} (genes by draws) and \code{per_gene_gis}.
#' @details Raw and Gamma operate directly on the shifted log matrix. The
#'   other workflows reconstruct nonnegative integer counts and refit the
#'   normalization on every draw, as in SEQC arm (iv). Gamma is evaluated
#'   algebraically on the unshifted contrast because median centring cancels
#'   the common contrast shift exactly (Corollary 1); this also preserves ties.
#' @export
compute_gis <- function(expr_mat, condition, n_perturbations = 20, sigma = 1.0,
                        methods = c("raw", "gamma", "deseq2"), n_genes = 300,
                        ercc_counts = NULL) {
  if (!is.matrix(expr_mat) || !is.numeric(expr_mat) || nrow(expr_mat) < 1 ||
      any(!is.finite(expr_mat)) || any(expr_mat < 0)) {
    stop("expr_mat must be a finite nonnegative numeric matrix (genes x samples)")
  }
  if (length(condition) != ncol(expr_mat)) {
    stop("length(condition) must equal ncol(expr_mat)")
  }
  if (!all(condition %in% c(0, 1))) {
    stop("condition must be a binary vector with values 0 and 1")
  }
  if (sum(condition == 0) < 2 || sum(condition == 1) < 2) {
    stop("Each condition must have at least 2 samples")
  }
  if (!is.numeric(n_perturbations) || length(n_perturbations) != 1 ||
      !is.finite(n_perturbations) || n_perturbations %% 1 != 0 ||
      n_perturbations < 2) {
    stop("n_perturbations must be an integer of at least 2")
  }
  if (!is.numeric(n_genes) || length(n_genes) != 1 || !is.finite(n_genes) ||
      n_genes %% 1 != 0 || n_genes < 1) {
    stop("n_genes must be a positive integer")
  }
  if (!is.numeric(sigma) || length(sigma) != 1 || !is.finite(sigma) || sigma < 0) {
    stop("sigma must be finite and nonnegative")
  }
  methods <- match.arg(methods, c("raw", "gamma", "deseq2", "edger", "uq",
                                  "ruvg", "edaseq"), several.ok = TRUE)
  packages <- c(edger = "edgeR", ruvg = "RUVSeq", edaseq = "EDASeq")
  for (package in unname(packages[intersect(methods, names(packages))])) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Install ", package, " to use its workflow")
    }
  }
  if ("ruvg" %in% methods) {
    ercc_counts <- .gis_ercc(expr_mat, ercc_counts)
  }

  contrast <- function(z) {
    rowMeans(z[, condition == 1, drop = FALSE]) -
      rowMeans(z[, condition == 0, drop = FALSE])
  }
  z <- log(expr_mat + 1)
  genes <- head(order(apply(z, 1, stats::sd), decreasing = TRUE), n_genes)
  labels <- rownames(expr_mat)
  if (is.null(labels)) labels <- paste0("Gene", seq_len(nrow(expr_mat)))
  gene_ranks <- function(statistic) {
    audited <- statistic[genes]
    if (any(!is.finite(audited))) stop("A workflow returned non-finite gene statistics")
    rank(-abs(audited), ties.method = "average")
  }

  offsets <- matrix(stats::rnorm(n_perturbations * ncol(z), sd = sigma),
                    nrow = n_perturbations, byrow = TRUE)
  ranks <- setNames(lapply(methods, function(method) {
    matrix(NA_real_, length(genes), n_perturbations, dimnames = list(labels[genes], NULL))
  }), methods)
  count_methods <- setdiff(methods, c("raw", "gamma"))
  if ("gamma" %in% methods) {
    ranks$gamma[] <- gene_ranks(gamma_projection(contrast(z)))
  }
  for (draw in seq_len(n_perturbations)) {
    shifted <- sweep(z, 2, offsets[draw, ], "+")
    if ("raw" %in% methods) ranks$raw[, draw] <- gene_ranks(contrast(shifted))
    if (length(count_methods)) {
      counts <- pmax(round(exp(shifted) - 1), 0)
      if (any(!is.finite(counts))) stop("The perturbation overflowed count reconstruction")
      for (method in count_methods) {
        normalized <- .gis_log_counts(counts, condition, method, ercc_counts)
        ranks[[method]][, draw] <- gene_ranks(contrast(normalized))
      }
    }
  }

  per_gene <- lapply(ranks, apply, 1, stats::sd)
  results <- data.frame(method = methods, GIS = unname(vapply(per_gene, mean, numeric(1))))
  structure(results, class = c("gaugerna_gis", "data.frame"), genes = genes,
            n_perturbations = n_perturbations, offsets = offsets, ranks = ranks,
            per_gene_gis = per_gene)
}

#' Print method for gaugerna_gis objects
#' @param x A gaugerna_gis object.
#' @param ... Additional arguments (ignored).
#' @export
print.gaugerna_gis <- function(x, ...) {
  cat("GaugeRNA GIS Results (rank positions)\n")
  cat(sprintf("  Perturbations: %d\n", attr(x, "n_perturbations")))
  print.data.frame(x, row.names = FALSE, digits = 4)
  invisible(x)
}

.gis_ercc <- function(counts, ercc) {
  if (!is.matrix(ercc) || !is.numeric(ercc) || nrow(ercc) < 1 ||
      any(!is.finite(ercc)) || any(ercc < 0)) {
    stop("ruvg requires a finite nonnegative ercc_counts matrix for the same samples")
  }
  if (!is.null(colnames(counts)) && !is.null(colnames(ercc))) {
    if (anyDuplicated(colnames(counts)) || anyDuplicated(colnames(ercc)) ||
        !all(colnames(counts) %in% colnames(ercc))) {
      stop("ercc_counts sample names must match expr_mat")
    }
    ercc <- ercc[, colnames(counts), drop = FALSE]
  } else if (ncol(ercc) != ncol(counts)) {
    stop("Unnamed ercc_counts must have the same columns as expr_mat")
  }
  ercc
}

.gis_log_counts <- function(counts, condition, method, ercc) {
  if (method == "deseq2") {
    lc <- log(counts + 1)
    log_gm <- log(exp(rowMeans(lc)))
    sf <- exp(apply(lc, 2, function(column) stats::median(column - log_gm)))
    return(log(sweep(counts, 2, sf, "/") + 1))
  }
  if (method == "edger") {
    d <- edgeR::calcNormFactors(edgeR::DGEList(counts = counts), method = "TMM")
    return(log2(edgeR::cpm(d) + 1))
  }
  if (method == "uq") {
    q <- apply(counts, 2, function(column) {
      positive <- column[column > 0]
      if (length(positive)) stats::quantile(positive, 0.75) else 1
    })
    return(log(sweep(counts, 2, q, "/") + 1))
  }

  if (method == "ruvg") {
    combined <- rbind(counts, ercc)
    controls <- seq.int(nrow(counts) + 1L, nrow(combined))
    fit <- RUVSeq::RUVg(combined, controls, k = 1)
    return(log(fit$normalizedCounts[seq_len(nrow(counts)), , drop = FALSE] + 1))
  }
  if (is.null(colnames(counts))) colnames(counts) <- paste0("Sample", seq_len(ncol(counts)))
  if (is.null(rownames(counts)) || anyDuplicated(rownames(counts))) {
    rownames(counts) <- paste0("Feature", seq_len(nrow(counts)))
  }
  se <- EDASeq::newSeqExpressionSet(
    counts, phenoData = data.frame(condition = condition, row.names = colnames(counts))
  )
  fit <- EDASeq::betweenLaneNormalization(se, which = "full", offset = TRUE, round = FALSE)
  log(EDASeq::normCounts(fit) + 1)
}
