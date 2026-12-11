#' Archived Pearson-based package example
#'
#' An archived example containing Pearson-based scores for
#' three differential expression methods across three RNA-seq datasets.
#' These scores document the original package example. The revised manuscript
#' defines GIS in rank positions and its SEQC reference is in Table 3.
#'
#' @format A data frame with 9 rows and 6 variables:
#' \describe{
#'   \item{Dataset}{Character. The dataset name: "RNA-seq_v1", "RNA-seq_v2", or "scRNA-seq".}
#'   \item{Method}{Character. The differential expression method: "raw", "gamma", or "deseq2".}
#'   \item{GIS}{Numeric. The archived Pearson-based score. Lower values indicate more gauge-stable results.}
#'   \item{mean_stability}{Numeric. Mean stability across perturbations.}
#'   \item{sd_stability}{Numeric. Standard deviation of stability across perturbations.}
#'   \item{n_genes}{Integer. Number of genes in the dataset.}
#' }
#'
#' @source GaugeRNA version 0.1.0 package example.
#'
#' @examples
#' data(gis_paper_results)
#' print(gis_paper_results)
#'
#' # Find the best method for each dataset
#' best_methods <- tapply(gis_paper_results$GIS, gis_paper_results$Dataset,
#'                        function(x) gis_paper_results$Method[which.min(x)])
#' print(best_methods)
"gis_paper_results"