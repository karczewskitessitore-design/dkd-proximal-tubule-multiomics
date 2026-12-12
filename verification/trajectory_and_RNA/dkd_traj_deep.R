options(warn=1)
f <- "data/processed/dkd_pt_trajectory.rds"
pt <- readRDS(f)
meta <- attr(pt,"meta.data")
u <- attr(attr(pt,"reductions")[["umap"]], "cell.embeddings")
score <- meta$pseudotime
alt <- rank(u[rownames(meta),1])/nrow(u)
cat("persisted version:",as.character(attr(pt,"version")),"; R serialization writer:",as.character(infoRDS(f)$writer_version),"\n")
cat("umap dims",dim(u),"finite",sum(is.finite(score)),"range",range(score,na.rm=TRUE),"rank-equivalent",isTRUE(all.equal(unname(score),unname(alt))),"rank correlation",cor(score,alt,method="spearman",use="complete.obs"),"\n")
print(head(cbind(score,alt),3))
print(sapply(list(healthy=score[meta$cell_type=="PT_Healthy"],inj=score[meta$cell_type=="PT_Injured"]),median,na.rm=TRUE))
cat("tools:",names(attr(pt,"tools")),"misc:",names(attr(pt,"misc")),"\n")
for (f in list.files("data/processed",pattern="rds$",full.names=TRUE)) print(c(basename(f),writer=as.character(infoRDS(f)$writer_version)))
o <- "results/trajectory/pt_pseudotime_score_correlations.csv"
stats <- read.csv(o)
delta <- sapply(stats$feature,function(s)cor(score,meta[[s]],method="spearman",use="complete.obs"))-stats$rho
cat("max difference in 17 stored correlations",max(abs(delta)),"\n")
cat("plot file",file.exists("results/trajectory/01_pt_pseudotime_umap.pdf"),"Monocle3 plot",file.exists("results/trajectory/01_pt_monocle3_pseudotime.pdf"),"\n")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1)
out <- args[1]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write.csv(data.frame(input=basename(f <- "data/processed/dkd_pt_trajectory.rds"),writer_version=as.character(infoRDS(f)$writer_version),seurat_object_version=as.character(attr(pt,"version")),n=nrow(meta),finite=sum(is.finite(score)),min=min(score,na.rm=T),max=max(score,na.rm=T),matches_umap_rank=isTRUE(all.equal(unname(score),unname(alt))),umap_rank_rho=cor(score,alt,method="spearman",use="complete.obs"),max_abs_difference_in_table=max(abs(delta))),file.path(out,"dkd_deep_trajectory.csv"),row.names=FALSE)
