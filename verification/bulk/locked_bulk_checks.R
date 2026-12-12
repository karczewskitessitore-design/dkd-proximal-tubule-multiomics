# Run from the project root. Rscript locked_bulk_checks.R [output_directory]
# Requires glmnet and standard R. DKD_RLIB can point to an additional R package library.
if (nzchar(Sys.getenv("DKD_RLIB"))) .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
suppressPackageStartupMessages(library(glmnet))
args <- commandArgs(trailingOnly=TRUE)
output_dir <- if (length(args)) args[1] else "."
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
stopifnot(dir.exists(output_dir))
save_table <- function(x, name) write.csv(x, file.path(output_dir, name), row.names=FALSE)
train <- readRDS("data/bulk/GSE96804_cleaned.rds")
rf <- read.csv("results/bulk_ml/rf_gene_importance.csv")$gene
svm <- read.csv("results/bulk_ml/svm_gene_weights.csv")$gene
hubs <- read.csv("results/bulk_ml/final_ml_hub_genes.csv")$hub_gene
# Evaluate only the dataset-independent candidate list function in the archived script.
assignments <- parse(file.path(Sys.getenv("DKD_CODE_ROOT", "."), "05_bulk_ml_clinical.R"), encoding="UTF-8")
cmd <- Filter(function(x) is.call(x) && identical(x[[1]], as.name("<-")) &&
                              identical(x[[2]], as.name("collect_candidate_genes")), as.list(assignments))
stopifnot(length(cmd)==1)
eval(cmd[[1]])
pool <- intersect(collect_candidate_genes(), rownames(train$expr))
stopifnot(!anyDuplicated(rf), setequal(rf, svm), all(rf %in% pool))
model_genes <- intersect(pool, rf)
gene_variance <- apply(train$expr,1,var,na.rm=TRUE)
network_genes <- head(names(sort(gene_variance,decreasing=TRUE)),5000)
y <- as.integer(train$group=="DKD")
n <- length(y)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(12345)
fold <- sample(rep(seq_len(10), length.out=n))
save_table(data.frame(sample=colnames(train$expr),group=train$group,fold=fold), "training_folds.csv")
x <- t(train$expr[model_genes,,drop=FALSE])
la <- cv.glmnet(x,y,family="binomial",alpha=1,foldid=fold,type.measure="deviance")
# Set the axis direction to the historical plotting convention.
pdf(file.path(output_dir,"lasso_reconstructed.pdf"),width=7,height=5)
plot(la,sign.lambda=1)
dev.off()
coefs <- as.matrix(coef(la,s="lambda.min"))[,1]
selected <- intersect(model_genes,names(coefs)[coefs!=0])
n_top <- max(5,ceiling(0.4*length(rf)))
rf_top <- head(rf,n_top)
svm_top <- head(svm,n_top)
both <- intersect(rf_top,svm_top)
rebuilt <- Reduce(intersect,list(selected,rf_top,svm_top))
if(!length(rebuilt)) rebuilt <- intersect(rf_top,union(selected,svm_top))
save_table(data.frame(gene=model_genes,in_WGCNA_top5000=model_genes %in% network_genes,lasso_coef=coefs[model_genes],lasso_nonzero=model_genes %in% selected,rf_archive_rank=match(model_genes,rf),svm_archive_rank=match(model_genes,svm),intersect_rf_svm=model_genes %in% both,rebuilt_panel=model_genes %in% rebuilt,archived_panel=model_genes %in% hubs),"feature_reconstruction.csv")
save_table(data.frame(candidate_pool_n=length(pool),classifier_inputs_n=length(model_genes),inputs_in_WGCNA_top5000=sum(model_genes %in% network_genes),top_per_rank=n_top,two_way_overlap=length(both),lambda_min=la$lambda.min,lambda_1se=la$lambda.1se,intercept=coefs[1],lasso_nonzero=length(selected),strict_intersection=paste(intersect(both,selected),collapse="|"),matches_archived=setequal(hubs,rebuilt),rerun_R=as.character(getRversion()),rerun_glmnet=as.character(packageVersion("glmnet")),fold_seed=12345),"feature_reconstruction_summary.csv")
save_table(data.frame(lambda=la$lambda,mean_deviance=la$cvm,cv_se=la$cvsd,n_nonzero=la$nzero),"lasso_cv_trace.csv")

# Replicate the archived ridge recipe in training, then freeze its scaling and scoring rule.
raw <- t(train$expr[hubs,,drop=FALSE])
xt <- scale(raw)
center <- attr(xt, "scaled:center")
divisor <- attr(xt, "scaled:scale")
ridge <- cv.glmnet(xt,y,family="binomial",alpha=0,foldid=fold,type.measure="deviance")
slopes <- as.matrix(coef(ridge,s="lambda.min"))[,1]
save_table(data.frame(term=names(slopes),coefficient=slopes,train_mean=c(NA,center),train_sd=c(NA,divisor),lambda_min=ridge$lambda.min), "ridge_training_parameters.csv")
auc_pair <- function(pos,neg) {
  diffs <- outer(pos,neg,"-")
  mean((diffs>0)+0.5*(diffs==0))
}
out <- list()
pred <- list()
for(id in c("GSE30528","GSE30529")) {
  val <- readRDS(file.path("data","bulk",paste0(id,"_cleaned.rds")))
  M <- t(val$expr[hubs,,drop=FALSE])
  X <- scale(M,center=center,scale=divisor)
  # The logit always increases toward DKD. Do not let ROC software choose orientation.
  lp <- as.numeric(predict(ridge,newx=X,s="lambda.min",type="link"))
  stopifnot(max(abs(as.numeric(X %*% slopes[hubs] + slopes[1]) - lp))<1e-8)
  case <- lp[val$group=="DKD"]
  ctrl <- lp[val$group=="Control"]
  set.seed(20261212)
  boot <- replicate(2000,auc_pair(sample(case,length(case),TRUE),sample(ctrl,length(ctrl),TRUE)))
  ci <- quantile(boot,c(.025,.975),names=FALSE,type=7)
  historic_scaling <- as.numeric(predict(ridge,newx=scale(M),s="lambda.min",type="link"))
  out[[id]] <- data.frame(cohort=id,n_case=length(case),n_control=length(ctrl),auc_locked=auc_pair(case,ctrl),ci_low=ci[1],ci_high=ci[2],bootstrap_n=2000,bootstrap_seed=20261212,auc_with_cohort_scaling_fixed_direction=auc_pair(historic_scaling[val$group=="DKD"],historic_scaling[val$group=="Control"]))
  pred[[id]] <- data.frame(cohort=id,sample=rownames(M),group=val$group,linear_predictor=lp)
}
save_table(do.call(rbind,out),"ridge_locked_external_auc.csv")
save_table(do.call(rbind,pred),"ridge_locked_external_predictions.csv")
writeLines(capture.output(sessionInfo()),file.path(output_dir,"bulk_session_info.txt"))
print(read.csv(file.path(output_dir, "feature_reconstruction_summary.csv")))
print(do.call(rbind,out))
