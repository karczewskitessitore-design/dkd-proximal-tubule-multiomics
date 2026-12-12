# ==============================================================================
# 08a_revision_stats_and_pseudobulk.R
# Supplemental statistical rigor for peer-review revision:
#   1) GSE131882 donor-level paired pseudobulk (n = 6 donors: PT_Injured vs PT_Healthy)
#   2) GSE131882 donor-level % PT_Injured and receiver SenMayo_Score
#   3) KPMP 27-10071 multi-ring (Core / 1-Ring / 2-Ring / 3-Ring / Bg) distance decay
#   4) Locked 8-gene multivariable ridge model trained on GSE96804 -> GSE30528 & GSE30529 ROC
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(glmnet)
  library(pROC)
})

dir.create("results/revision", recursive = TRUE, showWarnings = FALSE)

message("=== [1/4] GSE131882 donor-level pseudobulk & proportions ===")
seu <- readRDS("data/processed/dkd_scored_seurat.rds")
DefaultAssay(seu) <- "RNA"
meta <- seu@meta.data

# Donor-level cell proportions & receiver SenMayo
prop_df <- meta %>%
  group_by(sample_id, condition) %>%
  summarise(
    n_total = n(),
    n_pt = sum(cell_type %in% c("PT_Healthy", "PT_Injured")),
    n_pt_healthy = sum(cell_type == "PT_Healthy"),
    n_pt_injured = sum(cell_type == "PT_Injured"),
    pct_pt_injured_of_pt = 100 * n_pt_injured / pmax(n_pt, 1),
    pct_pt_injured_of_total = 100 * n_pt_injured / pmax(n_total, 1),
    mean_SenMayo_Fibroblast = mean(SenMayo_Score[cell_type == "Fibroblast"], na.rm = TRUE),
    mean_SenMayo_Podocyte = mean(SenMayo_Score[cell_type == "Podocyte"], na.rm = TRUE),
    mean_SenMayo_Endothelial = mean(SenMayo_Score[cell_type == "Endothelial"], na.rm = TRUE),
    mean_SenMayo_PT_Injured = mean(SenMayo_Score[cell_type == "PT_Injured"], na.rm = TRUE),
    mean_SenMayo_PT_Healthy = mean(SenMayo_Score[cell_type == "PT_Healthy"], na.rm = TRUE),
    .groups = "drop"
  )
write.csv(prop_df, "results/revision/gse131882_donor_proportions.csv", row.names = FALSE)
print(prop_df)

# Donor-level paired PT_Injured vs PT_Healthy comparison (n = 6 donors)
pt_cells <- meta %>% filter(cell_type %in% c("PT_Healthy", "PT_Injured"))
score_feats <- c(
  "SenMayo_Score", "Lipid_Perox_Score", "Mito_Homeo_Score",
  "Metab_Fatty_acid_degradation", "Metab_Citrate_cycle_TCA_cycle_",
  "Metab_Oxidative_phosphorylation", "Metab_Sphingolipid_metabolism"
)
gene_feats <- c("VCAM1", "HAVCR1", "ALOX5", "ACSL4", "CDKN1A", "PPARG", "LPCAT3")
expr_mat <- GetAssayData(seu, assay = "RNA", layer = "data")

pt_cell_ids <- rownames(pt_cells)
for (g in gene_feats) {
  if (g %in% rownames(expr_mat)) {
    pt_cells[[g]] <- as.numeric(expr_mat[g, pt_cell_ids])
  }
}

pb_list <- list()
for (feat in c(score_feats, intersect(gene_feats, rownames(expr_mat)))) {
  by_donor <- pt_cells %>%
    group_by(sample_id, cell_type) %>%
    summarise(val = mean(.data[[feat]], na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = cell_type, values_from = val) %>%
    filter(!is.na(PT_Healthy) & !is.na(PT_Injured))
  n_pairs <- nrow(by_donor)
  diffs <- by_donor$PT_Injured - by_donor$PT_Healthy
  tt_p <- tryCatch(t.test(by_donor$PT_Injured, by_donor$PT_Healthy, paired = TRUE)$p.value, error = function(e) NA_real_)
  wx_p <- tryCatch(wilcox.test(by_donor$PT_Injured, by_donor$PT_Healthy, paired = TRUE, exact = FALSE)$p.value, error = function(e) NA_real_)
  pb_list[[feat]] <- data.frame(
    feature = feat,
    feature_type = ifelse(feat %in% score_feats, "Pathway_or_Module_Score", "LogNorm_Expression"),
    n_donors = n_pairs,
    mean_donor_PT_Healthy = mean(by_donor$PT_Healthy),
    mean_donor_PT_Injured = mean(by_donor$PT_Injured),
    mean_paired_diff = mean(diffs),
    n_donors_same_dir = ifelse(mean(diffs) >= 0, sum(diffs > 0), sum(diffs < 0)),
    paired_ttest_p = tt_p,
    paired_wilcox_p = wx_p,
    stringsAsFactors = FALSE
  )
}
pb_df <- bind_rows(pb_list)
pb_df$paired_ttest_fdr <- p.adjust(pb_df$paired_ttest_p, method = "BH")
write.csv(pb_df, "results/revision/gse131882_donor_pseudobulk_pt.csv", row.names = FALSE)
print(pb_df)

rm(seu, expr_mat, pt_cells, meta); gc()

message("=== [2/4] KPMP 27-10071 multi-ring spatial distance decay ===")
sp <- readRDS("data/processed/spatial_27-10071_scored.rds")
coords <- GetTissueCoordinates(sp)
if (all(c("imagerow", "imagecol") %in% colnames(coords))) {
  xy <- as.matrix(coords[, c("imagecol", "imagerow")])
} else {
  xy <- apply(as.matrix(coords[, 1:2]), 2, as.numeric)
}
dmat <- as.matrix(dist(xy))
diag(dmat) <- NA_real_
# Hex grid nearest-neighbor spacing
nn_dists <- apply(dmat, 1, function(r) min(r, na.rm = TRUE))
d_step <- median(nn_dists, na.rm = TRUE)

q75 <- quantile(sp$PT_Injured, 0.75, na.rm = TRUE)
high_idx <- which(sp$PT_Injured >= q75)
min_dist_to_high <- apply(dmat[, high_idx, drop = FALSE], 1, function(r) min(c(Inf, r), na.rm = TRUE))
min_dist_to_high[high_idx] <- 0

zone <- ifelse(min_dist_to_high == 0, "0_Core_High",
        ifelse(min_dist_to_high <= 1.35 * d_step, "1_Ring",
        ifelse(min_dist_to_high <= 2.35 * d_step, "2_Ring",
        ifelse(min_dist_to_high <= 3.35 * d_step, "3_Ring", "4_Distant_Bg"))))

sp_feats <- intersect(c("LPCAT3", "Lipid_Reprog_Score", "ALOX5", "SenMayo_Score", "Fibrosis_Score", "Fibroblast", "FN1"), colnames(sp@meta.data))
sp_decay_list <- list()
for (sf in sp_feats) {
  vals <- as.numeric(sp@meta.data[[sf]])
  tmp <- data.frame(zone = zone, val = vals) %>%
    group_by(zone) %>%
    summarise(n_spots = n(), mean_val = mean(val, na.rm = TRUE), median_val = median(val, na.rm = TRUE), .groups = "drop") %>%
    mutate(feature = sf, spearman_vs_dist = suppressWarnings(cor(vals, min_dist_to_high, method = "spearman", use = "complete.obs")),
           spearman_p = suppressWarnings(cor.test(vals, min_dist_to_high, method = "spearman", exact = FALSE)$p.value))
  sp_decay_list[[sf]] <- tmp
}
sp_decay_df <- bind_rows(sp_decay_list) %>% select(feature, zone, n_spots, mean_val, median_val, spearman_vs_dist, spearman_p)
write.csv(sp_decay_df, "results/revision/spatial_27-10071_multiring_decay.csv", row.names = FALSE)
print(sp_decay_df %>% filter(zone %in% c("0_Core_High", "1_Ring", "2_Ring", "3_Ring", "4_Distant_Bg")))
rm(sp, dmat, xy); gc()

message("=== [3/4] Locked 8-gene multivariable model (GSE96804 -> GSE30528 & GSE30529) ===")
c96804 <- readRDS("data/bulk/GSE96804_cleaned.rds")
c30528 <- readRDS("data/bulk/GSE30528_cleaned.rds")
c30529 <- readRDS("data/bulk/GSE30529_cleaned.rds")

hubs <- c("LPCAT3", "SLCO2A1", "PRKCZ", "LRRC8B", "PTGS2", "CPT1A", "PPARGC1A", "FN1")
common_hubs <- Reduce(intersect, list(hubs, rownames(c96804$expr), rownames(c30528$expr), rownames(c30529$expr)))

zscore_samples <- function(mat, genes) {
  sub <- t(mat[genes, , drop = FALSE])
  scale(sub)
}

X_tr <- zscore_samples(c96804$expr, common_hubs)
y_tr <- ifelse(c96804$group == "DKD", 1, 0)

set.seed(12345)
cv_ridge <- cv.glmnet(X_tr, y_tr, family = "binomial", alpha = 0, nfolds = 10)

eval_locked <- function(cohort, cname) {
  X_te <- zscore_samples(cohort$expr, common_hubs)
  prob <- as.numeric(predict(cv_ridge, newx = X_te, s = "lambda.min", type = "response"))
  r <- roc(cohort$group, prob, quiet = TRUE)
  ci_v <- as.numeric(ci.auc(r))
  data.frame(
    cohort = cname,
    n_samples = length(cohort$group),
    n_features = length(common_hubs),
    features = paste(common_hubs, collapse = ";"),
    auc = as.numeric(auc(r)),
    ci_low = ci_v[1],
    ci_high = ci_v[3],
    stringsAsFactors = FALSE
  )
}

locked_res <- bind_rows(
  eval_locked(c96804, "GSE96804_Train_Apparent"),
  eval_locked(c30528, "GSE30528_Glom_External"),
  eval_locked(c30529, "GSE30529_TubInt_External")
)
write.csv(locked_res, "results/revision/bulk_multigene_locked_roc.csv", row.names = FALSE)
print(locked_res)
message("=== Completed 08a_revision_stats_and_pseudobulk.R! ===")
