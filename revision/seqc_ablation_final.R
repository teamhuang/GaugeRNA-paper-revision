# ============================================================
# GaugeRNA revision: SEQC ablation, pseudocount sensitivity,
# convergence + bootstrap uncertainty, split-sample GIS-vs-truth
#
# Corrected version (supersedes seqc_ablation.R / seqc_ablation_resume.R).
# Fixes vs the first draft:
#   (1) UQ uses the published uq_norm estimator (75th pct of positive
#       counts) throughout, NOT calcNormFactors(method="upperquartile"),
#       whose CPM-based estimate does not reproduce the published GIS.
#   (2) The idealized diagnostic (lambda -> 0) computes raw/Gamma on
#       log(K'), not on log(K' + 1) with a unit back-shift.
#   (3) Arm (ii) (size-factor-only perturbation) sets raw/Gamma to 0
#       analytically: with counts untouched, raw and Gamma are exactly
#       invariant, so their GIS is 0 by construction.
#   (4) The perturbation stream is drawn sequentially per draw
#       (a <- rnorm(S) inside the loop), exactly as in
#       p1_comprehensive_final.R. A 100-draw matrix filled row-major
#       is identical in content, but the stream is regenerated
#       sequentially here so that draws 21-100 continue the same
#       generator state as the published protocol.
#   (5) Arm (iv) is calibrated against the published protocol
#       (verify_seed456.R) and must reproduce raw 18.805 / DESeq2
#       7.204 / edgeR 3.318 / UQ 0.385 / Gamma 0.
#   (6) UQ at lambda = 20 no longer errors: the estimator is the
#       published quantile rule and does not depend on log(0).
#
# Usage: Rscript seqc_ablation_final.R [SEED] [PREFIX]
#   SEED 456 + prefix "s456f_" = canonical run (published stream)
#   SEED 42  + no prefix       = stream-robustness check
# ============================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(RUVSeq)
  library(EDASeq)
})

options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
SEED <- as.integer(args[1])  # required, pass 456 or 42 explicitly
PREFIX <- if (length(args) >= 2) args[2] else paste0("s", SEED, "f_")
outpath <- function(name) paste0("revision/results/", PREFIX, name)
dir.create("revision/results", showWarnings = FALSE, recursive = TRUE)
LOG <- file(outpath("seqc_ablation_log.txt"), open = "wt")
logmsg <- function(...) { cat(..., "\n"); cat(..., "\n", file = LOG) }
logmsg("Stream seed:", SEED, "; prefix:", PREFIX, "; R", R.version.string)

seqc <- readRDS("data_acquisition/processed_data/seqc_uhr_hbr.rds")
counts <- as.matrix(seqc$counts)
condition <- seqc$condition
G <- nrow(counts); S <- ncol(counts)
idxU <- which(condition == "UHR"); idxH <- which(condition == "HBR")
ercc <- as.matrix(readRDS("data_acquisition/processed_data/seqc_ercc.rds")$counts)
ercc <- ercc[, colnames(counts)]
logmsg("Data:", G, "x", S, "; UHR", length(idxU), "HBR", length(idxH), "; ERCC", nrow(ercc))

# ---- one pre-generated stream, sequential per draw (published protocol) ----
set.seed(SEED)
A100 <- matrix(NA_real_, 100, S)
for (i in 1:100) A100[i, ] <- rnorm(S, 0, 1.0)
A20 <- A100[1:20, , drop = FALSE]

# Alternative streams for stream-robustness (Optional 3): uniform in
# [-r, r] (a bounded, non-Gaussian perturbation) and Student-t(3)
# (heavy-tailed). Same magnitude scale (SD = 1) so that GIS is comparable.
SD_PERT <- 1.0
set.seed(SEED)
A20_unif <- matrix(runif(20 * S, -sqrt(3) * SD_PERT, sqrt(3) * SD_PERT), 20, S)
set.seed(SEED)
A20_t3   <- matrix(rt(20 * S, df = 3) / sqrt(3), 20, S)   # rt variance = df/(df-2)

Z1 <- log(counts + 1)
top300 <- order(apply(Z1, 1, sd), decreasing = TRUE)[1:300]

# ---- method pipelines ----
sf_median_ratios <- function(K, lambda) {
  lc <- log(K + lambda)
  gm <- exp(rowMeans(lc))
  gm[gm == 0 | !is.finite(gm)] <- NA
  sf <- apply(lc, 2, function(x) median((x - log(gm))[!is.na(gm)], na.rm = TRUE))
  exp(sf)
}
# Published UQ estimator: 75th pct of strictly positive counts per sample.
uq_factors <- function(K) {
  apply(K, 2, function(x) { q <- quantile(x[x > 0], 0.75); if (q == 0) q <- 1; q })
}
deseq2_D <- function(K, lambda, sf_override = NULL) {
  sf <- if (is.null(sf_override)) sf_median_ratios(K, lambda) else sf_override
  ln <- log(sweep(K, 2, sf, "/") + lambda)
  rowMeans(ln[, idxU, drop = FALSE]) - rowMeans(ln[, idxH, drop = FALSE])
}
edger_D <- function(K, lambda, nf_override = NULL, method = "TMM") {
  d <- DGEList(counts = K)
  d <- if (is.null(nf_override)) calcNormFactors(d, method = method)
       else { d$samples$norm.factors <- nf_override; d }
  lc <- log2(cpm(d) + lambda)
  rowMeans(lc[, idxU, drop = FALSE]) - rowMeans(lc[, idxH, drop = FALSE])
}
uq_D <- function(K, lambda, q_override = NULL) {
  q <- if (is.null(q_override)) uq_factors(K) else q_override
  ln <- log(sweep(K, 2, q, "/") + lambda)
  rowMeans(ln[, idxU, drop = FALSE]) - rowMeans(ln[, idxH, drop = FALSE])
}
edaseq_D <- function(K, lambda, offset_override = NULL) {
  se <- newSeqExpressionSet(as.matrix(K),
        phenoData = data.frame(condition = condition, row.names = colnames(K)))
  if (is.null(offset_override)) {
    sn <- betweenLaneNormalization(se, which = "full", offset = TRUE, round = FALSE)
    nm <- normCounts(sn)
  } else {
    nm <- sweep(K, 2, exp(offset_override), "/")
  }
  ln <- log(nm + lambda)
  rowMeans(ln[, idxU, drop = FALSE]) - rowMeans(ln[, idxH, drop = FALSE])
}
ruvg_fit <- function(K) {
  comb <- rbind(K, ercc)
  ei <- (nrow(K) + 1):nrow(comb)
  se <- newSeqExpressionSet(as.matrix(comb),
        phenoData = data.frame(condition = condition, row.names = colnames(comb)))
  fit <- RUVg(se, rownames(comb)[ei], k = 1)
  list(norm = normCounts(fit)[1:nrow(K), , drop = FALSE], fit = fit)
}
ruvg_D <- function(K, lambda, divisor_override = NULL) {
  nm <- if (is.null(divisor_override)) ruvg_fit(K)$norm
        else sweep(ruvg_norm_orig, 2, divisor_override, "/")
  ln <- log(nm + lambda)
  rowMeans(ln[, idxU, drop = FALSE]) - rowMeans(ln[, idxH, drop = FALSE])
}
raw_D  <- function(Z) rowMeans(Z[, idxU, drop = FALSE]) - rowMeans(Z[, idxH, drop = FALSE])
gamma_D <- function(D) D - median(D)
gis_from_D <- function(D, genes = top300) rank(-abs(D[genes]), ties.method = "average")
gis_summary <- function(rank_mat) {
  pg <- apply(rank_mat, 1, sd)
  c(GIS_mean = mean(pg), GIS_median = median(pg), GIS_SD = sd(pg))
}
methods7 <- c("raw", "DESeq2", "edgeR", "UQ", "RUVg", "EDASeq", "Gamma")

# ---- baseline normalizations (arm ii) ----
logmsg("Baseline normalizations for arm (ii)...")
sf0 <- sf_median_ratios(counts, 1)
nfT0 <- calcNormFactors(DGEList(counts = counts), method = "TMM")$samples$norm.factors
q0 <- uq_factors(counts)
se0 <- newSeqExpressionSet(counts,
       phenoData = data.frame(condition = condition, row.names = colnames(counts)))
sn0 <- betweenLaneNormalization(se0, which = "full", offset = TRUE, round = FALSE)
off0 <- as.numeric(assayData(sn0)$offset[1, ])
ruvg_norm_orig <- ruvg_fit(counts)$norm
g_ref <- which.max(rowMeans(counts))
ruvg_div0 <- counts[g_ref, ] / ruvg_norm_orig[g_ref, ]
logmsg("EDASeq offset SD across genes (samples 1-5):",
       paste(round(apply(assayData(sn0)$offset[1:50, ], 2, sd)[1:5], 6), collapse = ", "))
logmsg("RUVg divisor SD across genes (top-20 high-count genes, samples 1-5):",
       paste(round(apply(counts[which(rowMeans(counts) > 100)[1:20], 1:5] /
                         ruvg_norm_orig[which(rowMeans(counts) > 100)[1:20], 1:5], 2, sd), 6),
             collapse = ", "))

run_arm <- function(arm, draws = A20, lambda = 1, genes = top300,
                    Zbase = log(counts + lambda), ideal = FALSE) {
  n <- nrow(draws)
  ranks <- setNames(lapply(methods7, function(m) matrix(NA_real_, length(genes), n)), methods7)
  for (i in seq_len(n)) {
    a <- draws[i, ]; ea <- exp(a)
    if (arm == "i") {
      Kp <- sweep(counts, 2, ea, "*")
      Zp <- if (ideal) log(Kp) else log(Kp + lambda)
    } else if (arm == "iii") {
      Kp <- round(sweep(counts, 2, ea, "*"))
      Zp <- if (ideal) log(pmax(Kp, 1)) else log(Kp + lambda)
    } else if (arm == "iv") {
      Zp <- Zbase + matrix(a, G, S, byrow = TRUE)
      Kp <- pmax(round(exp(Zp) - lambda), 0)
    } else if (arm == "ii") {
      Kp <- counts; Zp <- Zbase
    }
    if (arm == "ii") {
      ranks$raw[, i] <- 0; ranks$Gamma[, i] <- 0   # counts untouched -> exact invariance
    } else {
      ranks$raw[, i]   <- gis_from_D(raw_D(Zp), genes)
      ranks$Gamma[, i] <- gis_from_D(gamma_D(raw_D(Zp)), genes)
    }
    ranks$DESeq2[, i] <- tryCatch(gis_from_D(
      if (ideal) { sf <- sf_median_ratios(Kp, 0); ln <- log(sweep(Kp, 2, sf, "/"))
                   rowMeans(ln[, idxU]) - rowMeans(ln[, idxH]) }
      else if (arm == "ii") deseq2_D(counts, lambda, sf_override = sf0 * ea)
      else deseq2_D(Kp, lambda), genes),
      error = function(e) rep(NA_real_, length(genes)))
    ranks$edgeR[, i] <- tryCatch(gis_from_D(
      if (ideal) { d <- calcNormFactors(DGEList(counts = Kp), method = "TMM")
                   lc <- log2(cpm(d)); rowMeans(lc[, idxU]) - rowMeans(lc[, idxH]) }
      else if (arm == "ii") edger_D(counts, lambda, nf_override = nfT0 * ea)
      else edger_D(Kp, lambda), genes),
      error = function(e) rep(NA_real_, length(genes)))
    ranks$UQ[, i] <- tryCatch(gis_from_D(
      if (ideal) uq_D(Kp, 0) else if (arm == "ii") uq_D(counts, lambda, q_override = q0 * ea)
      else uq_D(Kp, lambda), genes),
      error = function(e) rep(NA_real_, length(genes)))
    ranks$EDASeq[, i] <- tryCatch(gis_from_D(
      if (ideal) { se <- newSeqExpressionSet(as.matrix(Kp),
                    phenoData = data.frame(condition = condition, row.names = colnames(Kp)))
                   ln <- log(normCounts(betweenLaneNormalization(se, which = "full",
                                offset = TRUE, round = FALSE)))
                   rowMeans(ln[, idxU]) - rowMeans(ln[, idxH]) }
      else if (arm == "ii") edaseq_D(counts, lambda, offset_override = off0 + a)
      else edaseq_D(Kp, lambda), genes),
      error = function(e) rep(NA_real_, length(genes)))
    ranks$RUVg[, i] <- if (ideal) rep(NA_real_, length(genes)) else tryCatch(gis_from_D(
      if (arm == "ii") ruvg_D(counts, lambda, divisor_override = ruvg_div0 * ea)
      else ruvg_D(Kp, lambda), genes),
      error = function(e) rep(NA_real_, length(genes)))
    if (i %% 5 == 0) logmsg("  arm", arm, "lambda", lambda, "draw", i, "/", n)
  }
  sumtab <- t(sapply(ranks, function(rm) {
    if (all(is.na(rm))) c(GIS_mean = NA, GIS_median = NA, GIS_SD = NA) else gis_summary(rm)
  }))
  list(ranks = ranks, summary = sumtab)
}

# ================= MAIN FOUR ARMS =================
logmsg("\n=== Four-arm ablation (sigma = 1, 20 draws, lambda = 1, top300) ===")
arms <- c("i", "ii", "iii", "iv")
arm_res <- list(); arm_rows <- list()
for (arm in arms) {
  logmsg("Running arm", arm, "...")
  res <- run_arm(arm); arm_res[[arm]] <- res
  arm_rows[[arm]] <- data.frame(arm = arm, method = rownames(res$summary),
                                res$summary, row.names = NULL)
}
arm_tab <- do.call(rbind, arm_rows)
write.csv(arm_tab, outpath("seqc_ablation_arms.csv"), row.names = FALSE)
saveRDS(arm_res, outpath("seqc_ablation_ranks.rds"))
logmsg("Four-arm GIS table:"); print(arm_tab, row.names = FALSE)

pub <- c(raw = 18.8049593545233, DESeq2 = 7.20439531308953,
         edgeR = 3.31836614769647, UQ = 0.385019068459006, Gamma = 0)
iv <- arm_tab[arm_tab$arm == "iv", ]
iv <- setNames(iv$GIS_mean, iv$method)
logmsg("Arm (iv) vs published values:")
for (m in names(pub)) logmsg(sprintf("  %-8s arm_iv = %.4f  published = %.4f  diff = %.4f",
                                     m, iv[m], pub[m], iv[m] - pub[m]))

# ================= PSEUDOCOUNT GRID (arm iv) =================
logmsg("\n=== Pseudocount grid (arm iv, 20 draws, top300 fixed at lambda=1) ===")
pc_rows <- list()
for (lambda in c(0.5, 1, 5, 20)) {
  logmsg("lambda =", lambda)
  res <- run_arm("iv", lambda = lambda, Zbase = log(counts + lambda))
  pc_rows[[as.character(lambda)]] <- data.frame(lambda = lambda,
    method = rownames(res$summary), res$summary, row.names = NULL)
}
pc_tab <- do.call(rbind, pc_rows)
pc_tab$note <- ifelse(pc_tab$method == "RUVg",
  "RUVSeq internal log transform fixed; lambda applies only to the LD statistic", "")
write.csv(pc_tab, outpath("seqc_pseudocount_grid.csv"), row.names = FALSE)
logmsg("Pseudocount grid:"); print(pc_tab, row.names = FALSE)

# ================= IDEALIZED DIAGNOSTIC =================
logmsg("\n=== Idealized diagnostic: lambda -> 0, no rounding, pure multiplicative ===")
keep_pos <- which(apply(counts, 1, min) >= 1)
top300_pos <- order(apply(log(counts[keep_pos, ]), 1, sd), decreasing = TRUE)[1:300]
logmsg("genes with all counts >= 1:", length(keep_pos))
ideal_res <- run_arm("i", genes = top300_pos, ideal = TRUE)
ideal_tab <- data.frame(arm = "idealized (lambda->0, no rounding)",
  method = rownames(ideal_res$summary), ideal_res$summary, row.names = NULL)
write.csv(ideal_tab, outpath("seqc_idealized_diagnostic.csv"), row.names = FALSE)
logmsg("Idealized diagnostic:"); print(ideal_tab, row.names = FALSE)

# ================= CONVERGENCE ON REAL DATA =================
logmsg("\n=== Convergence on real SEQC data (arm iv, lambda = 1, 100 draws) ===")
conv_methods <- c("raw", "DESeq2", "edgeR", "UQ", "EDASeq", "Gamma")
ranks100 <- setNames(lapply(conv_methods, function(m) matrix(NA_real_, 300, 100)), conv_methods)
for (i in 1:100) {
  a <- A100[i, ]; Zp <- Z1 + matrix(a, G, S, byrow = TRUE)
  Kp <- pmax(round(exp(Zp) - 1), 0); Dr <- raw_D(Zp)
  ranks100$raw[, i]   <- rank(-abs(Dr[top300]))
  ranks100$Gamma[, i] <- rank(-abs(gamma_D(Dr)[top300]))
  ranks100$DESeq2[, i] <- rank(-abs(deseq2_D(Kp, 1)[top300]))
  ranks100$edgeR[, i]  <- rank(-abs(edger_D(Kp, 1)[top300]))
  ranks100$UQ[, i]     <- rank(-abs(uq_D(Kp, 1)[top300]))
  ranks100$EDASeq[, i] <- tryCatch(rank(-abs(edaseq_D(Kp, 1)[top300])),
                                   error = function(e) rep(NA_real_, 300))
  if (i %% 20 == 0) logmsg("  convergence draw", i, "/ 100")
}
saveRDS(ranks100, outpath("seqc_ranks100.rds"))
conv_rows <- list()
for (m in conv_methods) {
  pg100 <- apply(ranks100[[m]], 1, sd)
  for (nn in c(5, 10, 20, 50, 100)) {
    pgn <- apply(ranks100[[m]][, 1:nn, drop = FALSE], 1, sd)
    conv_rows[[length(conv_rows) + 1]] <- data.frame(method = m, n_perturb = nn,
      GIS_mean = mean(pgn),
      spearman_per_gene_vs_100 = cor(pgn, pg100, method = "spearman"))
  }
}
conv_tab <- do.call(rbind, conv_rows)
for (m in conv_methods) {
  g20 <- conv_tab$GIS_mean[conv_tab$method == m & conv_tab$n_perturb == 20]
  idx <- conv_tab$method == m
  conv_tab$pct_change_vs_20[idx] <- if (is.finite(g20) && g20 > 0)
    (conv_tab$GIS_mean[idx] - g20) / g20 * 100 else NA
}
write.csv(conv_tab, outpath("seqc_convergence_real.csv"), row.names = FALSE)
logmsg("Convergence (real data):"); print(conv_tab, row.names = FALSE)

# ================= BOOTSTRAP =================
logmsg("\n=== Bootstrap over perturbation draws (B = 2000) ===")
set.seed(2026)
B <- 2000; boot_rows <- list()
for (m in methods7) {
  rm20 <- arm_res$iv$ranks[[m]]
  if (all(is.na(rm20))) next
  gis_b <- numeric(B)
  for (b in seq_len(B)) {
    cols <- sample.int(20, 20, replace = TRUE)
    gis_b[b] <- mean(apply(rm20[, cols, drop = FALSE], 1, sd))
  }
  boot_rows[[m]] <- data.frame(method = m, GIS_point = mean(apply(rm20, 1, sd)),
    CI_low = quantile(gis_b, 0.025), CI_high = quantile(gis_b, 0.975), boot_SD = sd(gis_b))
}
boot_tab <- do.call(rbind, boot_rows)
write.csv(boot_tab, outpath("seqc_bootstrap_ci.csv"), row.names = FALSE)
logmsg("Bootstrap 95% CIs:"); print(boot_tab, row.names = FALSE)

block_rows <- list()
for (m in conv_methods) {
  bl <- sapply(0:4, function(k) mean(apply(ranks100[[m]][, (k*20+1):((k+1)*20), drop = FALSE], 1, sd)))
  block_rows[[m]] <- data.frame(method = m, block = 1:5, GIS_mean = bl)
}
block_tab <- do.call(rbind, block_rows)
write.csv(block_tab, outpath("seqc_independent_blocks.csv"), row.names = FALSE)
logmsg("Independent 20-draw blocks:"); print(block_tab, row.names = FALSE)

# ================= STREAM ROBUSTNESS =================
# Same pipeline (arm iv), same audited genes, only the perturbation
# stream changes: Gaussian, uniform, Student-t(3).
logmsg("\n=== Stream robustness (arm iv, 20 draws, three perturbation laws) ===")
stream_rows <- list()
for (nm in c("gaussian", "uniform", "student_t3")) {
  dr <- switch(nm, gaussian = A20, uniform = A20_unif, student_t3 = A20_t3)
  logmsg("stream", nm, "SD of draws:", round(sd(as.vector(dr)), 4))
  res <- run_arm("iv", draws = dr)
  stream_rows[[nm]] <- data.frame(stream = nm, method = rownames(res$summary),
                                  res$summary, row.names = NULL)
}
stream_tab <- do.call(rbind, stream_rows)
write.csv(stream_tab, outpath("seqc_stream_robustness.csv"), row.names = FALSE)
logmsg("Stream robustness:"); print(stream_tab, row.names = FALSE)

# ================= SPLIT-SAMPLE =================
logmsg("\n=== Split-sample: GIS vs proxy-truth performance ===")
set.seed(2024)
h1U <- sample(idxU, length(idxU) %/% 2); h1H <- sample(idxH, length(idxH) %/% 2)
h2U <- setdiff(idxU, h1U); h2H <- setdiff(idxH, h1H); h2 <- c(h2H, h2U)
c2 <- factor(c(rep("HBR", length(h2H)), rep("UHR", length(h2U))), levels = c("HBR", "UHR"))
D_truth <- rowMeans(Z1[, h1U]) - rowMeans(Z1[, h1H])
is_de <- as.integer(abs(D_truth) > 1)
logmsg("Proxy DE genes (half 1, |logFC| > 1):", sum(is_de), "/", G)
auc_rank <- function(scores, labels) {
  n1 <- sum(labels == 1); n0 <- sum(labels == 0)
  r <- rank(scores, ties.method = "average")
  (sum(r[labels == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
K2 <- counts[, h2]; Z2 <- Z1[, h2]
# h2 indexes the full sample set; recompute half-2 indices within the subset.
iU2 <- which(c2 == "UHR"); iH2 <- which(c2 == "HBR")
D2 <- list()
D2$raw <- rowMeans(Z2[, iU2]) - rowMeans(Z2[, iH2]); D2$Gamma <- D2$raw - median(D2$raw)
sf2 <- sf_median_ratios(K2, 1)
D2$DESeq2 <- rowMeans(log(sweep(K2, 2, sf2, "/") + 1)[, iU2]) -
             rowMeans(log(sweep(K2, 2, sf2, "/") + 1)[, iH2])
D2$edgeR <- (function(lc) rowMeans(lc[, iU2]) - rowMeans(lc[, iH2]))(
  log2(cpm(calcNormFactors(DGEList(counts = K2), method = "TMM")) + 1))
D2$UQ <- (function(lc) rowMeans(lc[, iU2]) - rowMeans(lc[, iH2]))(
  log(sweep(K2, 2, uq_factors(K2), "/") + 1))
D2$EDASeq <- tryCatch({
  se2 <- newSeqExpressionSet(K2, phenoData = data.frame(condition = c2, row.names = colnames(K2)))
  ln <- log(normCounts(betweenLaneNormalization(se2, which = "full", offset = TRUE,
                                                round = FALSE)) + 1)
  rowMeans(ln[, iU2]) - rowMeans(ln[, iH2])
}, error = function(e) NULL)
D2$RUVg <- tryCatch({
  comb2 <- rbind(K2, ercc[, h2]); ei2 <- (nrow(K2)+1):nrow(comb2)
  seR2 <- newSeqExpressionSet(comb2, phenoData = data.frame(condition = c2, row.names = colnames(comb2)))
  nmR2 <- normCounts(RUVg(seR2, rownames(comb2)[ei2], k = 1))[1:nrow(K2), ]
  ln <- log(nmR2 + 1)
  rowMeans(ln[, iU2]) - rowMeans(ln[, iH2])
}, error = function(e) NULL)

A20_h2 <- A20[, h2, drop = FALSE]
top300_h2 <- order(apply(Z2, 1, sd), decreasing = TRUE)[1:300]
rk <- setNames(lapply(methods7, function(m) matrix(NA_real_, 300, 20)), methods7)
for (i in 1:20) {
  a <- A20_h2[i, ]; Zp2 <- Z2 + matrix(a, nrow(Z2), ncol(Z2), byrow = TRUE)
  Kp2 <- pmax(round(exp(Zp2) - 1), 0)
  Dr2 <- rowMeans(Zp2[, iU2]) - rowMeans(Zp2[, iH2])
  rk$raw[, i] <- rank(-abs(Dr2[top300_h2]))
  rk$Gamma[, i] <- rank(-abs((Dr2 - median(Dr2))[top300_h2]))
  # deseq2_D/edger_D/uq_D/edaseq_D take their group means from the global
  # idxU/idxH, which index the full 160-sample matrix; the half-2 subset
  # needs its own indices (iU2/iH2), so compute the group difference here.
  rk$DESeq2[, i] <- rank(-abs((function(lc) rowMeans(lc[, iU2]) - rowMeans(lc[, iH2]))(
    log(sweep(Kp2, 2, sf_median_ratios(Kp2, 1), "/") + 1))[top300_h2]))
  rk$edgeR[, i] <- rank(-abs((function(lc) rowMeans(lc[, iU2]) - rowMeans(lc[, iH2]))(
    log2(cpm(calcNormFactors(DGEList(counts = Kp2), method = "TMM")) + 1))[top300_h2]))
  rk$UQ[, i] <- rank(-abs((function(lc) rowMeans(lc[, iU2]) - rowMeans(lc[, iH2]))(
    log(sweep(Kp2, 2, uq_factors(Kp2), "/") + 1))[top300_h2]))
  rk$EDASeq[, i] <- tryCatch(rank(-abs((function(lc) rowMeans(lc[, iU2]) - rowMeans(lc[, iH2]))(
    log(normCounts(betweenLaneNormalization(
      newSeqExpressionSet(Kp2, phenoData = data.frame(condition = c2, row.names = colnames(Kp2))),
      which = "full", offset = TRUE, round = FALSE)) + 1))[top300_h2])),
    error = function(e) rep(NA_real_, 300))
  rk$RUVg[, i] <- tryCatch({
    comb_p <- rbind(Kp2, ercc[, h2]); ei_p <- (nrow(Kp2)+1):nrow(comb_p)
    seR_p <- newSeqExpressionSet(comb_p, phenoData = data.frame(condition = c2, row.names = colnames(comb_p)))
    nmR_p <- normCounts(RUVg(seR_p, rownames(comb_p)[ei_p], k = 1))[1:nrow(Kp2), ]
    ln <- log(nmR_p + 1); rank(-abs((rowMeans(ln[, iU2]) - rowMeans(ln[, iH2]))[top300_h2]))
  }, error = function(e) rep(NA_real_, 300))
}
gis_h2 <- sapply(methods7, function(m) mean(apply(rk[[m]], 1, sd)))

perf_rows <- list()
for (m in methods7) {
  if (is.null(D2[[m]])) { perf_rows[[m]] <- data.frame(method = m, AUC = NA, kendall_tau = NA,
    dir_acc = NA, GIS_half2 = gis_h2[m]); next }
  perf_rows[[m]] <- data.frame(method = m, AUC = auc_rank(abs(D2[[m]]), is_de),
    kendall_tau = cor(D2[[m]], D_truth, method = "kendall"),
    dir_acc = mean(sign(D2[[m]]) == sign(D_truth)), GIS_half2 = gis_h2[m])
}
perf_tab <- do.call(rbind, perf_rows)
ok <- complete.cases(perf_tab)
rho_auc <- cor(perf_tab$GIS_half2[ok], perf_tab$AUC[ok], method = "spearman")
rho_tau <- cor(perf_tab$GIS_half2[ok], perf_tab$kendall_tau[ok], method = "spearman")
write.csv(perf_tab, outpath("seqc_split_sample_gis_vs_perf.csv"), row.names = FALSE)
logmsg("Split-sample:"); print(perf_tab, row.names = FALSE)
logmsg("Spearman(GIS, AUC) =", round(rho_auc, 3), "; Spearman(GIS, tau) =", round(rho_tau, 3),
       "; n methods =", sum(ok))

# Per-gene: GIS on half 2 vs cross-half direction concordance. GIS is computed
# on the top-300 assayed genes only; to avoid the rank-truncation artefact,
# concordance is measured with the rank-preserving Z-rank statistic computed on
# half 1 vs half 2 (both logFC estimates on all genes, |.| rank on half 1).
rk_all <- matrix(NA_real_, G, 20)
for (i in 1:20) {
  Zp2 <- Z2 + matrix(A20_h2[i, ], G, ncol(Z2), byrow = TRUE)
  rk_all[, i] <- rank(-abs(rowMeans(Zp2[, iU2]) - rowMeans(Zp2[, iH2])), ties.method = "average")
}
pg_gis <- apply(rk_all, 1, sd)   # top-300 genes carry the audited values
concord <- sign(D2$raw) == sign(D_truth)
wil <- wilcox.test(pg_gis[concord], pg_gis[!concord])
auc_gis_disc <- auc_rank(pg_gis, as.integer(!concord))
set.seed(99)
perm_auc <- replicate(1000, auc_rank(sample(pg_gis), as.integer(!concord)))
conc_tab <- data.frame(n_genes = G, n_concordant = sum(concord), n_discordant = sum(!concord),
  mean_GIS_concordant = mean(pg_gis[concord]), mean_GIS_discordant = mean(pg_gis[!concord]),
  wilcox_p = wil$p.value, AUC_GIS_predicts_discordance = auc_gis_disc,
  perm_AUC_mean = mean(perm_auc), perm_AUC_sd = sd(perm_auc),
  perm_p = mean(perm_auc >= auc_gis_disc),
  note = "GIS includes rank-truncation tail for genes outside top-300; see Methods")
write.csv(conc_tab, outpath("seqc_pergene_gis_concordance.csv"), row.names = FALSE)
logmsg("Per-gene GIS vs cross-half concordance:"); print(conc_tab, row.names = FALSE)

logmsg("\nPackage versions:")
for (p in c("edgeR", "RUVSeq", "EDASeq")) logmsg(p, as.character(packageVersion(p)))
logmsg("DONE")
close(LOG)
