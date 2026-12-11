# Run from the GaugeRNA source workspace (R 4.3.3).
# Rscript reproduce_seqc_panels.R /path/to/source-data-output
out <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(out))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

seqc <- readRDS("data_acquisition/processed_data/seqc_uhr_hbr.rds")
meta <- readRDS("data_acquisition/processed_data/seqc_phenodata.rds")
K <- as.matrix(seqc$counts)
Z <- log1p(K)
stopifnot(identical(dim(K), c(34335L, 160L)), all(K >= 0), all(K == round(K)))
meta <- meta[match(colnames(K), meta$title), ]
stopifnot(identical(meta$title, colnames(K)))
site <- meta[["site:ch1"]]
flowcell <- meta[["flowcell:ch1"]]
group <- seqc$condition
stopifnot(!anyNA(flowcell), identical(unique(site), "BGI"))

grand <- mean(Z)
offset <- colMeans(Z) - grand
ss <- c(gene = ncol(Z)*sum((rowMeans(Z)-grand)^2),
        sample = nrow(Z)*sum(offset^2))
ss_total <- sum((Z-grand)^2)
ss <- c(ss, residual = ss_total - sum(ss))
write.csv(data.frame(component=names(ss), sum_of_squares=unname(ss),
                     percent=unname(100*ss/ss_total)),
          file.path(out,"Figure_2A_source_data.csv"),row.names=FALSE)
write.csv(data.frame(library=colnames(Z), flowcell, condition=group, sample_offset=offset),
          file.path(out,"Figure_2B_source_data.csv"), row.names=FALSE)

set.seed(456)
a <- replicate(20,rnorm(ncol(K)))
aud <- head(order(apply(Z,1,sd),decreasing=TRUE),300)
delta <- function(z, condition) rowMeans(z[,condition=="UHR",drop=FALSE]) -
                                rowMeans(z[,condition=="HBR",drop=FALSE])
center_median <- function(x) x - median(x)
center_mean <- function(x) x - mean(x)
norm_counts <- function(k) {
    zp <- log1p(k)
    sf <- exp(apply(zp-rowMeans(zp),2,median))
    log1p(sweep(k,2,sf,"/"))
}
rank_genes <- function(x) rank(-abs(x[aud]),ties.method="average")
archived <- readRDS("revision/results/s456f_seqc_ablation_ranks.rds")$iv$ranks
stopifnot(all(vapply(archived,nrow,0L)==length(aud)))
s1 <- do.call(rbind,lapply(names(archived),function(nm) {
    data.frame(method=nm, gene=rownames(K)[aud], draw_1=archived[[nm]][,1],
               draw_2=archived[[nm]][,2])
}))
write.csv(s1,file.path(out,"Supplementary_Figure_1_source_data.csv"),row.names=FALSE)

s5_stats <- setNames(vector("list",length(unique(flowcell))),unique(flowcell))
s5_gis <- lapply(names(s5_stats),function(site_flow) {
    j <- which(flowcell==site_flow)
    cond <- group[j]
    baseline <- delta(Z[,j,drop=FALSE],cond)
    s5_stats[[site_flow]] <<- cbind(raw=rank_genes(round(baseline,12)),
        ratio=rank_genes(delta(norm_counts(K[,j,drop=FALSE]),cond)),
        Gamma=rank_genes(round(center_median(baseline),12)))
    rank_by_draw <- vapply(seq_len(ncol(a)),function(draw) {
        z_shift <- sweep(Z[,j,drop=FALSE],2,a[j,draw],"+")
        k_shift <- pmax(round(expm1(z_shift)),0)
        d <- delta(z_shift,cond)
        c(rank_genes(round(d,12)),
          rank_genes(delta(norm_counts(k_shift),cond)),
          rank_genes(round(center_median(d),12)))
    },numeric(3*length(aud)))
    data.frame(flowcell=site_flow, n_UHR=sum(cond=="UHR"), n_HBR=sum(cond=="HBR"),
               method=c("raw","ratio","Gamma"),
               GIS=colMeans(matrix(apply(rank_by_draw,1,sd),ncol=3)))
})
write.csv(do.call(rbind,s5_gis),file.path(out,"Supplementary_Figure_5A_source_data.csv"), row.names=FALSE)
x <- s5_stats[[1]]
y <- s5_stats[[2]]
write.csv(data.frame(method=colnames(x), first_flowcell=names(s5_stats)[1],
             second_flowcell=names(s5_stats)[2],
             Kendall_tau=diag(cor(x,y,method="kendall"))),
          file.path(out,"Supplementary_Figure_5B_source_data.csv"),row.names=FALSE)

base <- delta(Z,group)
shifted <- delta(sweep(Z,2,a[,1],"+"),group)
s10 <- rbind(data.frame(method="raw", before=base[aud], after=shifted[aud]),
             data.frame(method="Gamma", before=center_median(base)[aud], after=center_median(shifted)[aud]),
             data.frame(method="CLR", before=center_mean(base)[aud], after=center_mean(shifted)[aud]))
stopifnot(max(abs(s10$after[s10$method!="raw"]-s10$before[s10$method!="raw"])) < 1e-10)
write.csv(s10,file.path(out,"Supplementary_Figure_10_source_data.csv"),row.names=FALSE)

# Export a fixed 20,000-gene matrix for the timed Python implementation.
j <- c(head(which(group=="UHR"),50),head(which(group=="HBR"),50))
write.table(K[seq_len(20000),j],file.path(out,"benchmark_counts.tsv"),sep="\t",row.names=FALSE,col.names=FALSE)
write.table(a[j,],file.path(out,"benchmark_draws.tsv"),sep="\t",row.names=FALSE,col.names=FALSE)
print(do.call(rbind,s5_gis))
print(100*ss/ss_total)
print(c(n=length(offset), mean=mean(offset), SD=sd(offset), min=min(offset), max=max(offset)))

