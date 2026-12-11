# ============================================================
# GaugeRNA revision: robustness of the 20-draw GIS values to the
# form of the perturbation law (Reviewer 2, Optional 3).
#
# Gaussian arm (iv) is the canonical seed-456 run, read from the
# saved rank array (s456f_seqc_ablation_ranks.rds) rather than
# recomputed. Uniform and Student-t(3) streams are run here with
# the same pipeline (arm iv, lambda = 1, same 300 audited genes).
# All streams are scaled to unit SD so that GIS is comparable.
#
# Usage: Rscript revision/seqc_stream_robustness.R
# ============================================================
suppressPackageStartupMessages({
  library(edgeR); library(RUVSeq); library(EDASeq)
})
options(stringsAsFactors = FALSE)
SEED <- 456L
LOG <- file("revision/results/s456f_seqc_stream_log.txt", open = "wt")
logmsg <- function(...) { cat(..., "\n"); cat(..., "\n", file = LOG) }

seqc <- readRDS("data_acquisition/processed_data/seqc_uhr_hbr.rds")
counts <- as.matrix(seqc$counts); condition <- seqc$condition
G <- nrow(counts); S <- ncol(counts)
idxU <- which(condition == "UHR"); idxH <- which(condition == "HBR")
ercc <- as.matrix(readRDS("data_acquisition/processed_data/seqc_ercc.rds")$counts)
ercc <- ercc[, colnames(counts)]
logmsg("Data:", G, "x", S, "; seed", SEED)

Z1 <- log(counts + 1)
top300 <- order(apply(Z1, 1, sd), decreasing = TRUE)[1:300]

sf_median_ratios <- function(K, lambda) {
  lc <- log(K + lambda); gm <- exp(rowMeans(lc)); gm[gm == 0 | !is.finite(gm)] <- NA
  exp(apply(lc, 2, function(x) median((x - log(gm))[!is.na(gm)], na.rm = TRUE)))
}
uq_factors <- function(K) apply(K, 2, function(x) { q <- quantile(x[x > 0], 0.75); if (q == 0) 1 else q })
Dd <- function(lc) rowMeans(lc[, idxU, drop = FALSE]) - rowMeans(lc[, idxH, drop = FALSE])
ruvg_D <- function(K, lambda) {
  comb <- rbind(K, ercc); ei <- (nrow(K) + 1):nrow(comb)
  se <- newSeqExpressionSet(as.matrix(comb),
        phenoData = data.frame(condition = condition, row.names = colnames(comb)))
  nm <- normCounts(RUVg(se, rownames(comb)[ei], k = 1))[1:nrow(K), , drop = FALSE]
  Dd(log(nm + lambda))
}
edaseq_D <- function(K, lambda) {
  se <- newSeqExpressionSet(as.matrix(K),
        phenoData = data.frame(condition = condition, row.names = colnames(K)))
  Dd(log(normCounts(betweenLaneNormalization(se, which = "full", offset = TRUE, round = FALSE)) + lambda))
}
gis_summary <- function(rm) { pg <- apply(rm, 1, sd)
  c(GIS_mean = mean(pg), GIS_median = median(pg), GIS_SD = sd(pg)) }

run_draws <- function(draws) {
  n <- nrow(draws)
  methods7 <- c("raw", "DESeq2", "edgeR", "UQ", "RUVg", "EDASeq", "Gamma")
  ranks <- setNames(lapply(methods7, function(m) matrix(NA_real_, 300, n)), methods7)
  for (i in seq_len(n)) {
    a <- draws[i, ]
    Zp <- Z1 + matrix(a, G, S, byrow = TRUE)
    Kp <- pmax(round(exp(Zp) - 1), 0)
    rawD <- Dd(Zp)
    ranks$raw[, i] <- rank(-abs(rawD[top300]))
    ranks$Gamma[, i] <- rank(-abs((rawD - median(rawD))[top300]))
    ranks$DESeq2[, i] <- rank(-abs(Dd(log(sweep(Kp, 2, sf_median_ratios(Kp, 1), "/") + 1))[top300]))
    ranks$edgeR[, i] <- rank(-abs(Dd(log2(cpm(calcNormFactors(DGEList(counts = Kp), method = "TMM")) + 1))[top300]))
    ranks$UQ[, i] <- rank(-abs(Dd(log(sweep(Kp, 2, uq_factors(Kp), "/") + 1))[top300]))
    ranks$EDASeq[, i] <- tryCatch(rank(-abs(edaseq_D(Kp, 1)[top300])), error = function(e) rep(NA_real_, 300))
    ranks$RUVg[, i] <- tryCatch(rank(-abs(ruvg_D(Kp, 1)[top300])), error = function(e) rep(NA_real_, 300))
    logmsg("  draw", i, "/", n)
  }
  t(sapply(ranks, gis_summary))
}

# Gaussian: reuse the canonical saved ranks
arm_res <- readRDS("revision/results/s456f_seqc_ablation_ranks.rds")
gauss <- t(sapply(arm_res$iv$ranks, gis_summary))

set.seed(SEED)
streams <- list(
  uniform   = matrix(runif(20 * S, -sqrt(3), sqrt(3)), 20, S),
  student_t3 = matrix(rt(20 * S, df = 3) / sqrt(3), 20, S)
)
streams <- c(list(gaussian = NULL), streams)
rows <- list()
for (nm in names(streams)) {
  sm <- if (nm == "gaussian") gauss else run_draws(streams[[nm]])
  rows[[nm]] <- data.frame(stream = nm, method = rownames(sm), sm, row.names = NULL)
}
tab <- do.call(rbind, rows)
write.csv(tab, "revision/results/s456f_seqc_stream_robustness.csv", row.names = FALSE)
logmsg("Stream robustness (Gaussian = saved seed-456 arm iv):")
print(tab, row.names = FALSE)
logmsg("DONE")
close(LOG)
