# ============================================================
# GaugeRNA revision: GSE77288 — do gauge-sensitive genes recapitulate
# genes affected by sample-level technical variation?
# Response to Reviewer 2 Additional #5 (Sprang et al. 2024,
# Genome Biology, doi:10.1186/s13059-024-03331-6).
#
# HONEST DESCRIPTION OF THE DESIGN
#   GSE77288 (Tung et al. 2017) has 564 cells from 3 iPSC lines
#   (NA19098, NA19101, NA19239) and, for each line, 2-3 replicate
#   batches (wet-lab replicate samples, 51-85 cells each). The
#   per-individual replicate labels are therefore replicate *samples*,
#   not repeated measurements of the same cell. Comparing two
#   replicate samples of the same individual mixes genuine technical
#   variation (batch/depth/quality) with cell-to-cell biological and
#   sampling variance; it cannot cleanly isolate the former. We
#   describe the score accordingly and do not claim it is a pure
#   batch-effect score.
#
# Gauge sensitivity: per-gene raw-logFC GIS, 20 draws, sigma = 1,
#   seed 42, NA19098 vs NA19101 comparison (343 cells), ranks over
#   all 13,099 retained genes.
# Replicate-sensitivity score: RMS of the within-individual
#   replicate-sample mean log-expression differences (7 unordered
#   pairs over 8 replicate samples).
# Association: Spearman + top-decile overlap, 1000 gene-label
#   permutations for both.
# ============================================================

options(stringsAsFactors = FALSE)
dir.create("revision/results", showWarnings = FALSE, recursive = TRUE)
LOG <- file("revision/results/gse77288_batch_overlap_log.txt", open = "wt")
logmsg <- function(...) { cat(..., "\n"); cat(..., "\n", file = LOG) }

counts <- as.matrix(read.delim("data_acquisition/raw_data/GSE77288/molecules-filter.txt",
                               row.names = 1))
ann <- read.delim("data_acquisition/raw_data/GSE77288/annotation-filter.txt")
logmsg("Loaded:", nrow(counts), "genes x", ncol(counts), "cells;",
       length(unique(ann$individual)), "individuals;",
       length(unique(ann$batch)), "replicate samples (",
       min(table(ann$batch)), "-", max(table(ann$batch)), " cells each)")
stopifnot(ncol(counts) == nrow(ann))

individual <- ann$individual
batch <- ann$batch

# ---- biological comparison subset (published: NA19098 vs NA19101) ----
keep <- individual %in% c("NA19098", "NA19101")
K <- counts[, keep]
ind <- factor(individual[keep], levels = c("NA19098", "NA19101"))
gene_keep <- rowSums(K > 0) >= 10
K <- K[gene_keep, ]
G <- nrow(K); S <- ncol(K)
iA <- which(ind == "NA19101"); iB <- which(ind == "NA19098")
logmsg("Comparison subset:", G, "genes x", S, "cells; NA19098 =", length(iB),
       "NA19101 =", length(iA))

# ---- per-gene raw GIS (all retained genes) ----
Z <- log(K + 1)
set.seed(42)
A20 <- matrix(rnorm(20 * S, 0, 1), nrow = 20)
rk <- matrix(NA_real_, G, 20)
for (i in 1:20) {
  Zp <- Z + matrix(A20[i, ], G, S, byrow = TRUE)
  rk[, i] <- rank(-abs(rowMeans(Zp[, iA]) - rowMeans(Zp[, iB])), ties.method = "average")
}
pg_gis <- apply(rk, 1, sd)
logmsg("Per-gene raw GIS: mean =", round(mean(pg_gis), 3),
       " median =", round(median(pg_gis), 3))

# ---- per-gene replicate-sensitivity score (all 564 cells) ----
Zall <- log(counts[gene_keep, ] + 1)
batches <- unique(batch)
bmean <- sapply(batches, function(b) rowMeans(Zall[, batch == b, drop = FALSE]))
colnames(bmean) <- batches
bind <- sub("[.].*", "", batches)
pairs <- list()
for (nd in unique(bind)) {
  bb <- batches[bind == nd]
  if (length(bb) >= 2) {
    cb <- combn(bb, 2)
    for (j in seq_len(ncol(cb))) pairs[[length(pairs) + 1]] <- cb[, j]
  }
}
logmsg("Within-individual replicate-sample pairs:", length(pairs))
pair_diff <- sapply(pairs, function(p) bmean[, p[1]] - bmean[, p[2]])
rep_sens <- sqrt(rowMeans(pair_diff^2))
scalar_offset <- apply(pair_diff, 2, median)
logmsg("Scalar pair offsets (median across genes):",
       paste(round(scalar_offset, 4), collapse = ", "))
logmsg("Mean |scalar offset| =", round(mean(abs(scalar_offset)), 4),
       "; number positive =", sum(scalar_offset > 0), "of", length(scalar_offset))

# ---- association with permutation floor ----
rho <- cor(pg_gis, rep_sens, method = "spearman")
q90_g <- quantile(pg_gis, 0.9); q90_b <- quantile(rep_sens, 0.9)
top_g <- pg_gis >= q90_g; top_b <- rep_sens >= q90_b
overlap <- sum(top_g & top_b)
expected <- sum(top_g) * sum(top_b) / G
hp <- phyper(overlap - 1, sum(top_b), G - sum(top_b), sum(top_g), lower.tail = FALSE)
set.seed(7)
perm_rho <- numeric(1000); perm_ov <- numeric(1000)
for (p in 1:1000) {
  gp <- sample(pg_gis)
  perm_rho[p] <- cor(gp, rep_sens, method = "spearman")
  perm_ov[p] <- sum((gp >= q90_g) & top_b)
}
res <- data.frame(
  n_genes = G, n_cells_comparison = S, n_cells_total = ncol(counts),
  n_individuals = length(unique(individual)), n_replicate_samples = length(batches),
  n_pairs = length(pairs),
  spearman_GIS_vs_replicate_sens = rho,
  perm_rho_mean = mean(perm_rho), perm_rho_sd = sd(perm_rho),
  perm_p_rho_positive = mean(perm_rho >= rho),
  perm_p_rho_abs = mean(abs(perm_rho) >= abs(rho)),
  top_decile_overlap = overlap, expected_overlap = expected,
  fold_enrichment = overlap / expected, hypergeom_p = hp,
  perm_p_overlap = mean(perm_ov >= overlap),
  mean_abs_scalar_offset = mean(abs(scalar_offset)))
write.csv(res, "revision/results/gse77288_gis_batch_association.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(K), per_gene_GIS = pg_gis,
                     replicate_sensitivity_RMS = rep_sens),
          "revision/results/gse77288_per_gene_gis_batch.csv", row.names = FALSE)
logmsg("Association results:"); print(res, row.names = FALSE)

top300 <- order(apply(Z, 1, sd), decreasing = TRUE)[1:300]
logmsg("Within top-300 audit set: Spearman =",
       round(cor(pg_gis[top300], rep_sens[top300], method = "spearman"), 3))
close(LOG)
