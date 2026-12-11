# Run from the root of the extracted Supplementary Software archive:
# Rscript revision/verify_definition2_seqc.R
source("GaugeRNA/R/compute_gis.R")
source("GaugeRNA/R/gamma_projection.R")

seqc <- readRDS("data_acquisition/processed_data/seqc_uhr_hbr.rds")
ercc <- readRDS("data_acquisition/processed_data/seqc_ercc.rds")
stopifnot(identical(dim(seqc$counts), c(34335L, 160L)),
          sum(seqc$condition == "UHR") == 80, sum(seqc$condition == "HBR") == 80)

methods <- c("raw", "deseq2", "edger", "uq", "ruvg", "edaseq", "gamma")
set.seed(456)
fit <- compute_gis(as.matrix(seqc$counts), as.integer(seqc$condition == "UHR"),
                   methods = methods, ercc_counts = as.matrix(ercc$counts))
reference <- read.csv("revision/results/s456f_seqc_ablation_arms.csv")
reference <- subset(reference, arm == "iv")
reference <- reference[match(fit$method, tolower(reference$method)), ]
stopifnot(!anyNA(reference$method))
result <- data.frame(method = reference$method, GIS = fit$GIS,
                     archived_GIS = reference$GIS_mean,
                     absolute_difference = abs(fit$GIS - reference$GIS_mean))
write.csv(result, "revision/results/definition2_seqc_arm_iv.csv", row.names = FALSE)
print(result, row.names = FALSE, digits = 12)
stopifnot(all(result$absolute_difference < 1e-9), fit$GIS[fit$method == "gamma"] == 0)
cat(R.version.string, "\n")
for (package in c("edgeR", "EDASeq", "RUVSeq")) {
  cat(package, as.character(utils::packageVersion(package)), "\n")
}
