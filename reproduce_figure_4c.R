# Run from the source workspace: Rscript reproduce_figure_4c.R /path/to/output.csv
dest <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(!is.na(dest))
x <- readRDS("data_acquisition/processed_data/seqc_uhr_hbr.rds")
K <- as.matrix(x$counts)
U <- which(x$condition=="UHR")
H <- which(x$condition=="HBR")
Z <- log1p(K)
genes <- head(order(apply(Z,1,sd),decreasing=TRUE),300)
set.seed(20261210)
u <- sample(U)
h <- sample(H)
set.seed(456)
draws <- replicate(20,rnorm(ncol(K)))
contrast <- function(z,n) rowMeans(z[,seq_len(n),drop=FALSE]) -
                           rowMeans(z[,n+seq_len(n),drop=FALSE])
rankgenes <- function(delta) rank(-abs(delta[genes]),ties.method="average")
out <- lapply(c(5,10,20,40,80),function(n) {
  j <- c(u[seq_len(n)],h[seq_len(n)])
  ranks <- lapply(seq_len(ncol(draws)),function(q) {
    zp <- sweep(Z[,j,drop=FALSE],2,draws[j,q],"+")
    kp <- pmax(round(exp(zp)-1),0)
    delta <- contrast(zp,n)
    lc <- log1p(kp)
    sf <- exp(apply(lc-rowMeans(lc),2,median))
    cbind(raw=rankgenes(round(delta,12)),
          DESeq2=rankgenes(contrast(log1p(sweep(kp,2,sf,"/")),n)),
          Gamma=rankgenes(round(delta-median(delta),12)))
  })
  m <- simplify2array(ranks)
  data.frame(n_per_group=n,method=colnames(ranks[[1]]),
             GIS_mean=apply(m,2,function(v) mean(apply(v,1,sd))))
})
write.csv(do.call(rbind,out),dest,row.names=FALSE)

