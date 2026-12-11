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
SEED <- if (length(args) >= 1) as.integer(args[1]) else 456L
PREFIX <- if (length(args) >= 2) args[2] else "s456f_"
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


# ================= RESUME: SPLIT-SAMPLE ONLY =================
# Reruns only the split-sample section (the rest of the run is saved).
logmsg("RESUME: split-sample only; loading saved ranks")
arm_res <- readRDS(outpath("seqc_ablation_ranks.rds"))
ranks100 <- readRDS(outpath("seqc_ranks100.rds"))
# ================= SPLIT-SAMPLE =================# ================= SPLIT-SAMPLE =================
logmsg("
=== Split-sample: GIS vs proxy-truth performance ===")
Dd <- function(lc, u, h) rowMeans(lc[, u, drop = FALSE]) - rowMeans(lc[, h, drop = FALSE])
split_deseq2 <- function(K, l, u, h) {
  lc <- log(K + l); gm <- exp(rowMeans(lc)); gm[gm == 0 | !is.finite(gm)] <- NA
  sf <- exp(apply(lc, 2, function(x) median((x - log(gm))[!is.na(gm)], na.rm = TRUE)))
  Dd(log(sweep(K, 2, sf, "/") + l), u, h)
}
split_edger <- function(K, l, u, h) {
  d <- calcNormFactors(DGEList(counts = K), method = "TMM")
  Dd(log2(cpm(d) + l), u, h)
}
split_uq <- function(K, l, u, h) Dd(log(sweep(K, 2, uq_factors(K), "/") + l), u, h)
split_edaseq <- function(K, l, u, h) {
  se <- newSeqExpressionSet(as.matrix(K), phenoData = data.frame(condition = c2, row.names = colnames(K)))
  Dd(log(normCounts(betweenLaneNormalization(se, which = "full", offset = TRUE, round = FALSE)) + l), u, h)
}
split_ruvg <- function(K, l, u, h, ercc2) {
  comb <- rbind(K, ercc2); ei <- (nrow(K) + 1):nrow(comb)
  se <- newSeqExpressionSet(as.matrix(comb), phenoData = data.frame(condition = c2, row.names = colnames(comb)))
  Dd(log(normCounts(RUVg(se, rownames(comb)[ei], k = 1))[1:nrow(K), , drop = FALSE] + l), u, h)
}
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
K2 <- counts[, h2]; Z2 <- Z1[, h2]; ercc2 <- ercc[, h2]
iU2 <- which(c2 == "UHR"); iH2 <- which(c2 == "HBR")
D2 <- list()
D2$raw <- Dd(Z2, iU2, iH2); D2$Gamma <- D2$raw - median(D2$raw)
D2$DESeq2 <- split_deseq2(K2, 1, iU2, iH2)
D2$edgeR  <- split_edger(K2, 1, iU2, iH2)
D2$UQ     <- split_uq(K2, 1, iU2, iH2)
D2$EDASeq <- tryCatch(split_edaseq(K2, 1, iU2, iH2), error = function(e) NULL)
D2$RUVg   <- tryCatch(split_ruvg(K2, 1, iU2, iH2, ercc2), error = function(e) NULL)

A20_h2 <- A20[, h2, drop = FALSE]
top300_h2 <- order(apply(Z2, 1, sd), decreasing = TRUE)[1:300]
rk <- setNames(lapply(methods7, function(m) matrix(NA_real_, 300, 20)), methods7)
for (i in 1:20) {
  a <- A20_h2[i, ]; Zp2 <- Z2 + matrix(a, nrow(Z2), ncol(Z2), byrow = TRUE)
  Kp2 <- pmax(round(exp(Zp2) - 1), 0)
  Dr2 <- Dd(Zp2, iU2, iH2)
  rk$raw[, i] <- rank(-abs(Dr2[top300_h2]))
  rk$Gamma[, i] <- rank(-abs((Dr2 - median(Dr2))[top300_h2]))
  rk$DESeq2[, i] <- rank(-abs(split_deseq2(Kp2, 1, iU2, iH2)[top300_h2]))
  rk$edgeR[, i] <- rank(-abs(split_edger(Kp2, 1, iU2, iH2)[top300_h2]))
  rk$UQ[, i] <- rank(-abs(split_uq(Kp2, 1, iU2, iH2)[top300_h2]))
  rk$EDASeq[, i] <- tryCatch(rank(-abs(split_edaseq(Kp2, 1, iU2, iH2)[top300_h2])),
                             error = function(e) rep(NA_real_, 300))
  rk$RUVg[, i] <- tryCatch(rank(-abs(split_ruvg(Kp2, 1, iU2, iH2, ercc2)[top300_h2])),
                           error = function(e) rep(NA_real_, 300))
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

# Per-gene restricted to the audited genes (avoids rank truncation):
# GIS of raw |logFC| on half 2 for the top-300 genes, related to
# cross-half direction concordance of those same genes.
rk_all <- matrix(NA_real_, 300, 20)
for (i in 1:20) {
  Zp2 <- Z2 + matrix(A20_h2[i, ], G, ncol(Z2), byrow = TRUE)
  rk_all[, i] <- rank(-abs((Dd(Zp2, iU2, iH2))[top300_h2]), ties.method = "average")
}
pg_gis <- apply(rk_all, 1, sd)
concord <- sign(D2$raw[top300_h2]) == sign(D_truth[top300_h2])
wil <- wilcox.test(pg_gis[concord], pg_gis[!concord])
auc_gis_disc <- auc_rank(pg_gis, as.integer(!concord))
set.seed(99)
perm_auc <- replicate(1000, auc_rank(sample(pg_gis), as.integer(!concord)))
conc_tab <- data.frame(n_genes = 300, n_concordant = sum(concord), n_discordant = sum(!concord),
  mean_GIS_concordant = mean(pg_gis[concord]), mean_GIS_discordant = mean(pg_gis[!concord]),
  wilcox_p = wil$p.value, AUC_GIS_predicts_discordance = auc_gis_disc,
  perm_AUC_mean = mean(perm_auc), perm_AUC_sd = sd(perm_auc),
  perm_p = mean(perm_auc >= auc_gis_disc),
  note = "top-300 audited genes only; ranks within the audited set")
write.csv(conc_tab, outpath("seqc_pergene_gis_concordance.csv"), row.names = FALSE)
logmsg("Per-gene GIS vs cross-half concordance (audited genes):"); print(conc_tab, row.names = FALSE)
logmsg("DONE (split-sample resume)")
close(LOG)
