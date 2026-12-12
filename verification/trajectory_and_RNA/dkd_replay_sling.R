args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1)
out <- args[1]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
if (nzchar(Sys.getenv("DKD_RLIB"))) .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
stopifnot(requireNamespace("slingshot",quietly=TRUE))
obj <- readRDS("data/processed/dkd_pt_trajectory.rds")
m <- attr(obj,"meta.data")
x <- attr(attr(obj,"reductions")[["umap"]],"cell.embeddings")
s <- slingshot::slingshot(x,clusterLabels=m$cell_type,start.clus="PT_Healthy")
val <- slingshot::slingPseudotime(s)[,1]
d <- data.frame(n=length(val),finite=sum(is.finite(val)),rho=cor(val,m$pseudotime,method="spearman",use="complete.obs"),max_diff=max(abs(val-m$pseudotime),na.rm=TRUE),slingshot=as.character(packageVersion("slingshot")),R=as.character(getRversion()))
print(d); write.csv(d,file.path(out,"dkd_deep_slingshot_replay.csv"),row.names=FALSE)
