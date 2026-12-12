# ==============================================================================
# 07a_render_pub_figures_R.R
# Composite publication-grade Figures 1, 2, 4, and 5 (300 DPI PDF + PNG)
# Uses ONLY verified pre-computed .rds and .csv outputs on disk.
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(pROC)
})

dir.create("results/publication_figures", recursive = TRUE, showWarnings = FALSE)
options(scipen = 0)

save_pub_fig <- function(plot_obj, stem, w, h) {
  pdf_path <- file.path("results/publication_figures", paste0(stem, ".pdf"))
  png_path <- file.path("results/publication_figures", paste0(stem, ".png"))
  ggsave(pdf_path, plot_obj, width = w, height = h, dpi = 300, bg = "white")
  ggsave(png_path, plot_obj, width = w, height = h, dpi = 300, bg = "white")
  message(">>> Saved ", pdf_path, " & ", png_path)
}

theme_pub <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30"),
      axis.title = element_text(size = base_size, face = "bold"),
      axis.text = element_text(size = base_size - 1, color = "black"),
      legend.title = element_text(size = base_size - 1, face = "bold"),
      legend.text = element_text(size = base_size - 1.5),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 1)
    )
}

ct_palette <- c(
  PT_Healthy     = "#1B9E77",
  PT_Injured     = "#D95F02",
  LOH            = "#7570B3",
  DCT            = "#E7298A",
  CNT            = "#66A61E",
  PC             = "#E6AB02",
  IC_A           = "#A6761D",
  IC_B           = "#666666",
  Podocyte       = "#1F78B4",
  PEC            = "#A6CEE3",
  Endothelial    = "#FB9A99",
  Mesangial_VSMC = "#B2DF8A",
  Fibroblast     = "#E31A1C",
  Immune_B       = "#CAB2D6",
  Immune_T       = "#6A3D9A"
)

# ==============================================================================
# FIGURE 1: Human DKD Single-Nucleus Transcriptomic Atlas (GSE131882)
# ==============================================================================
message("=== Rendering Figure 1 ===")
seu <- readRDS("data/processed/dkd_scored_seurat.rds")
DefaultAssay(seu) <- "RNA"

p1a <- DimPlot(seu, reduction = "umap", group.by = "cell_type", cols = ct_palette, label = TRUE, repel = TRUE, label.size = 3.0, pt.size = 0.25) +
  ggtitle("Human DKD snRNA-seq Atlas (n = 24,238 nuclei)") +
  theme_pub(9.5) + theme(legend.position = "right", plot.margin = margin(6, 8, 6, 6)) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))

p1b <- DimPlot(seu, reduction = "umap", group.by = "condition", cols = c(Control = "#377EB8", DKD = "#E41A1C"), pt.size = 0.25) +
  ggtitle("Condition (Ctrl: 13,963 | DKD: 10,275)") +
  theme_pub(9.5) + theme(legend.position = "bottom", plot.title = element_text(size = 9.5, face = "bold"), plot.margin = margin(6, 14, 6, 6))

comp_df <- seu@meta.data %>%
  group_by(condition, cell_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(condition) %>%
  mutate(prop = n / sum(n) * 100) %>%
  ungroup()

p1c <- ggplot(comp_df, aes(x = condition, y = prop, fill = cell_type)) +
  geom_bar(stat = "identity", width = 0.65, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = ct_palette) +
  labs(title = "Cell Proportions", x = NULL, y = "Percentage (%)", fill = "Cell Type") +
  theme_pub(9.5) + theme(legend.position = "none", plot.title = element_text(size = 9.5, face = "bold"), plot.margin = margin(6, 6, 6, 10))

marker_genes <- intersect(
  c("LRP2", "CUBN", "SLC34A1", "VCAM1", "HAVCR1", "PROM1",
    "SLC12A1", "SLC12A3", "AQP2", "ATP6V1G3",
    "NPHS1", "NPHS2", "PECAM1", "PDGFRB", "COL1A1", "PTPRC", "CD3D"),
  rownames(seu)
)
Idents(seu) <- factor(seu$cell_type, levels = names(ct_palette))
p1d <- DotPlot(seu, features = marker_genes, cols = c("grey92", "#B2182B"), dot.scale = 4.8) +
  coord_flip() +
  labs(title = "Canonical Renal Lineage & Tubular Injury Markers", x = NULL, y = NULL) +
  theme_pub(9.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.5),
        axis.text.y = element_text(size = 8.5))

fig1 <- ((p1a | p1b | p1c) + plot_layout(widths = c(1.55, 1.15, 0.85))) / p1d +
  plot_layout(heights = c(1.15, 1.0)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(face = "bold", size = 13)))
save_pub_fig(fig1, "Figure1_SingleCell_Atlas", 14.5, 10.5)

rm(p1a, p1b, p1c, p1d, fig1, comp_df)
gc()

# ==============================================================================
# FIGURE 2: PT Metabolic Reprogramming, Senescence & Slingshot Trajectory
# ==============================================================================
message("=== Rendering Figure 2 ===")
pt_sub <- subset(seu, subset = cell_type %in% c("PT_Healthy", "PT_Injured"))
pt_sub$cell_type <- factor(pt_sub$cell_type, levels = c("PT_Healthy", "PT_Injured"))

score_cols <- intersect(
  c("SenMayo_Score", "Lipid_Perox_Score", "Metab_Fatty_acid_degradation",
    "Metab_Citrate_cycle_TCA_cycle_", "Metab_Oxidative_phosphorylation", "Metab_Sphingolipid_metabolism"),
  colnames(pt_sub@meta.data)
)
score_labels <- c(
  SenMayo_Score = "SenMayo Senescence",
  Lipid_Perox_Score = "Lipid Peroxidation",
  Metab_Fatty_acid_degradation = "Fatty Acid Degradation",
  Metab_Citrate_cycle_TCA_cycle_ = "TCA Cycle",
  Metab_Oxidative_phosphorylation = "OXPHOS",
  Metab_Sphingolipid_metabolism = "Sphingolipid Metab."
)

pt_scores_long <- pt_sub@meta.data %>%
  select(cell_type, all_of(score_cols)) %>%
  pivot_longer(cols = all_of(score_cols), names_to = "pathway", values_to = "score") %>%
  mutate(pathway_label = recode(pathway, !!!score_labels))

p2a <- ggplot(pt_scores_long, aes(x = cell_type, y = score, fill = cell_type)) +
  geom_violin(trim = TRUE, alpha = 0.85, linewidth = 0.3) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.35) +
  facet_wrap(~pathway_label, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = c(PT_Healthy = "#1B9E77", PT_Injured = "#D95F02")) +
  labs(title = "PT_Injured vs PT_Healthy Metabolic & Senescence Scores", x = NULL, y = "Module Score") +
  theme_pub(9.5) + theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1))

ct_sum <- read.csv("results/metabolism_senescence/celltype_condition_score_summary.csv", stringsAsFactors = FALSE)
ct_delta <- ct_sum %>%
  select(cell_type, condition, mean_SenMayo) %>%
  pivot_wider(names_from = condition, values_from = mean_SenMayo) %>%
  mutate(delta = DKD - Control) %>%
  arrange(delta) %>%
  mutate(cell_type = factor(cell_type, levels = cell_type))

p2b <- ggplot(ct_delta, aes(x = cell_type, y = delta, fill = delta > 0)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  coord_flip() +
  scale_fill_manual(values = c("FALSE" = "#4575B4", "TRUE" = "#D73027"), guide = "none") +
  labs(title = "Paracrine SenMayo Shift (DKD - Control)", x = NULL, y = "Delta Mean SenMayo Score") +
  theme_pub(9.5)

pt_deg <- read.csv("results/metabolism_senescence/pt_candidate_genes_diff.csv", stringsAsFactors = FALSE) %>%
  filter(p_val < 0.05 | abs(avg_log2FC) > 0.25) %>%
  filter(!is.na(avg_log2FC)) %>%
  slice_head(n = 12) %>%
  mutate(gene = factor(gene, levels = rev(gene)),
         sig = ifelse(p_val_adj < 0.05, "FDR < 0.05", "Nominal / NS"))

p2c <- ggplot(pt_deg, aes(x = avg_log2FC, y = gene, fill = sig)) +
  geom_col(width = 0.68) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("FDR < 0.05" = "#D95F02", "Nominal / NS" = "grey70")) +
  labs(title = "PT_Injured vs PT_Healthy Marker & Lipid Genes", x = "avg_log2FC", y = NULL, fill = NULL) +
  theme_pub(9.5) + theme(legend.position = "bottom")

# Trajectory panel from dkd_pt_trajectory.rds
pt_traj <- readRDS("data/processed/dkd_pt_trajectory.rds")
traj_df <- data.frame(
  UMAP_1 = Embeddings(pt_traj, "umap")[, 1],
  UMAP_2 = Embeddings(pt_traj, "umap")[, 2],
  pseudotime = as.numeric(pt_traj$pseudotime),
  cell_type = pt_traj$cell_type,
  SenMayo_Score = pt_traj$SenMayo_Score,
  OXPHOS = pt_traj$Metab_Oxidative_phosphorylation,
  FA_Degrad = pt_traj$Metab_Fatty_acid_degradation
)
if ("Lipid_Perox_Score" %in% colnames(pt_traj@meta.data)) {
  traj_df$Lipid_Perox <- pt_traj$Lipid_Perox_Score
}

p2d <- ggplot(traj_df %>% filter(!is.na(pseudotime)), aes(x = UMAP_1, y = UMAP_2, color = pseudotime)) +
  geom_point(size = 0.55, alpha = 0.85) +
  scale_color_viridis_c(option = "plasma") +
  labs(title = "Slingshot PT Injury Trajectory (n = 6,724)", color = "Pseudotime") +
  theme_pub(9.5)

traj_long <- traj_df %>%
  filter(!is.na(pseudotime)) %>%
  select(pseudotime, SenMayo_Score, OXPHOS, FA_Degrad) %>%
  pivot_longer(cols = c(SenMayo_Score, OXPHOS, FA_Degrad), names_to = "metric", values_to = "val") %>%
  group_by(metric) %>%
  mutate(z_val = as.numeric(scale(val))) %>%
  ungroup() %>%
  mutate(metric = recode(metric,
    SenMayo_Score = "SenMayo_Score (rho=+0.175)",
    OXPHOS = "OXPHOS (rho=-0.262)",
    FA_Degrad = "FA Degradation (rho=-0.191)"
  ))

p2e <- ggplot(traj_long, aes(x = pseudotime, y = z_val, color = metric)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 5), se = TRUE, linewidth = 1.1) +
  scale_color_manual(values = c("#D73027", "#4575B4", "#1B9E77")) +
  labs(title = "Metabolic Collapse vs Senescence Across Pseudotime", x = "Slingshot Pseudotime", y = "Standardized Score (Z)", color = NULL) +
  theme_pub(9.5) + theme(legend.position = "bottom")

fig2 <- (p2a | (p2b / p2c)) / (p2d | p2e) +
  plot_layout(heights = c(1.15, 0.95)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(face = "bold", size = 13)))
save_pub_fig(fig2, "Figure2_Metabolism_Senescence_Trajectory", 14.5, 11)

rm(seu, pt_sub, pt_traj, traj_df, traj_long, pt_scores_long, ct_sum, ct_delta, pt_deg, p2a, p2b, p2c, p2d, p2e, fig2)
gc()

# ==============================================================================
# FIGURE 4: KPMP 53-Biopsy Spatial Transcriptomics Colocalization
# ==============================================================================
message("=== Rendering Figure 4 ===")
sp_rep <- readRDS("data/processed/spatial_27-10071_scored.rds")
DefaultAssay(sp_rep) <- "SCT"

# Extract tissue spatial coords cleanly across Seurat v5
coords <- GetTissueCoordinates(sp_rep)
if (all(c("imagerow", "imagecol") %in% colnames(coords))) {
  sx <- coords$imagecol
  sy <- -coords$imagerow
} else {
  sx <- as.numeric(coords[[1]])
  sy <- as.numeric(coords[[2]])
}
sp_df <- data.frame(
  x = sx,
  y = sy,
  PT_Injured = sp_rep$PT_Injured,
  SenMayo_Score = sp_rep$SenMayo_Score,
  Fibrosis_Score = sp_rep$Fibrosis_Score,
  LPCAT3 = sp_rep$LPCAT3
)

make_sp_panel <- function(df, col_name, title_txt, pal = "viridis") {
  ggplot(df, aes(x = x, y = y, color = .data[[col_name]])) +
    geom_point(size = 1.25) +
    coord_fixed() +
    scale_color_viridis_c(option = pal) +
    labs(title = title_txt, color = NULL) +
    theme_void(base_size = 9.5) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
          legend.position = "right", legend.key.height = unit(0.45, "cm"))
}

p4a_1 <- make_sp_panel(sp_df, "PT_Injured", "PT_Injured Prop.", "magma")
p4a_2 <- make_sp_panel(sp_df, "SenMayo_Score", "SenMayo Score", "inferno")
p4a_3 <- make_sp_panel(sp_df, "Fibrosis_Score", "Fibrosis Score", "viridis")
p4a_4 <- make_sp_panel(sp_df, "LPCAT3", "LPCAT3 (SCT)", "plasma")
p4a <- (p4a_1 | p4a_2 | p4a_3 | p4a_4) +
  plot_annotation(title = "Representative KPMP DKD Spatial Biopsy (27-10071)")

meta_cor <- read.csv("results/spatial/meta_spot_correlations_53_biopsies.csv", stringsAsFactors = FALSE) %>%
  filter(var1 < var2) %>%
  filter(
    (var1 %in% c("SenMayo_Score", "Fibrosis_Score", "PT_Injured", "Lipid_Reprog_Score")) |
    (var2 %in% c("SenMayo_Score", "Fibrosis_Score", "PT_Injured", "Lipid_Reprog_Score"))
  ) %>%
  mutate(pair = paste(var1, "<->", var2)) %>%
  filter(pair %in% c(
    "Fibroblast <-> SenMayo_Score",
    "Fibrosis_Score <-> SenMayo_Score",
    "Podocyte <-> SenMayo_Score",
    "FN1 <-> SenMayo_Score",
    "ALOX5 <-> SenMayo_Score",
    "CDKN1A <-> SenMayo_Score",
    "ACSL4 <-> Lipid_Reprog_Score",
    "ALOX5 <-> Lipid_Reprog_Score",
    "PT_Healthy <-> PT_Injured",
    "Fibroblast <-> PT_Injured",
    "Podocyte <-> PT_Injured",
    "Lipid_Reprog_Score <-> SenMayo_Score"
  )) %>%
  arrange(median_rho) %>%
  mutate(pair = factor(pair, levels = pair),
         sig_dir = ifelse(fdr < 0.05 & median_rho > 0, "Pos (FDR<0.05)",
                   ifelse(fdr < 0.05 & median_rho < 0, "Neg (FDR<0.05)", "NS")))

p4b <- ggplot(meta_cor, aes(x = median_rho, y = pair, color = sig_dir, size = pct_positive)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_segment(aes(x = 0, xend = median_rho, y = pair, yend = pair), linewidth = 0.7, alpha = 0.6) +
  geom_point() +
  scale_color_manual(values = c("Pos (FDR<0.05)" = "#D73027", "Neg (FDR<0.05)" = "#4575B4", "NS" = "grey60")) +
  labs(title = "53-Biopsy Spatial Spot Colocalization (Meta-Spearman rho)", x = "Median Spearman rho across Biopsies", y = NULL, color = NULL, size = "% Pos Biopsies") +
  theme_pub(9.5)

all_niche <- read.csv("results/spatial/all_samples_niche_enrichment.csv", stringsAsFactors = FALSE) %>%
  filter(score %in% c("LPCAT3", "Lipid_Reprog_Score", "ALOX5", "SenMayo_Score", "FN1")) %>%
  mutate(delta_niche_bg = mean_niche_ring - mean_background)
meta_niche <- read.csv("results/spatial/meta_niche_enrichment_53_biopsies.csv", stringsAsFactors = FALSE) %>%
  filter(score %in% c("LPCAT3", "Lipid_Reprog_Score", "ALOX5", "SenMayo_Score", "FN1")) %>%
  mutate(fdr_lbl = ifelse(fdr_niche_vs_bg < 0.001, sprintf("FDR=%.1e", fdr_niche_vs_bg), sprintf("FDR=%.3f", fdr_niche_vs_bg)))

p4c <- ggplot(all_niche, aes(x = reorder(score, delta_niche_bg, FUN = median), y = delta_niche_bg, fill = score)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_boxplot(width = 0.55, outlier.size = 0.9, alpha = 0.85) +
  geom_text(data = meta_niche, aes(x = score, y = max(all_niche$delta_niche_bg, na.rm = TRUE) * 0.92, label = fdr_lbl),
            inherit.aes = FALSE, size = 3.0, fontface = "bold") +
  coord_flip() +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  labs(title = "PT_Injured 1-Ring Niche Enrichment vs Background (53 Biopsies)", x = NULL, y = "Delta Score (1-Ring Niche - Background)") +
  theme_pub(9.5)

fig4 <- wrap_elements(p4a) / (p4b | p4c) +
  plot_layout(heights = c(0.85, 1.15)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(face = "bold", size = 13)))
save_pub_fig(fig4, "Figure4_KPMP_Spatial_Colocalization", 14.5, 9.5)

rm(sp_rep, sp_df, meta_cor, all_niche, meta_niche, p4a, p4b, p4c, fig4)
gc()

# ==============================================================================
# FIGURE 5: Bulk Machine Learning Hub Discovery & Nephroseq Clinical Validation
# ==============================================================================
message("=== Rendering Figure 5 ===")
wgcna_df <- read.csv("results/bulk_ml/wgcna_module_trait_cor.csv", stringsAsFactors = FALSE) %>%
  filter(module != "ME0") %>%
  mutate(is_hub_mod = module == "ME5",
         module = factor(module, levels = module[order(cor)]))

p5a <- ggplot(wgcna_df, aes(x = module, y = cor, fill = is_hub_mod)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = c("FALSE" = "#9ECAE1", "TRUE" = "#CB181D"), guide = "none") +
  coord_flip() +
  labs(title = "GSE96804 WGCNA Module-DKD Correlation", subtitle = "Unassigned grey bin (ME0) excluded", x = "Co-expression Module", y = "Pearson r (DKD vs Control)") +
  theme_pub(9.5)

rf_df <- read.csv("results/bulk_ml/rf_gene_importance.csv", stringsAsFactors = FALSE)
hubs <- read.csv("results/bulk_ml/final_ml_hub_genes.csv", stringsAsFactors = FALSE)$hub_gene
rf_top <- rf_df %>%
  slice_head(n = 15) %>%
  mutate(is_consensus = ifelse(gene %in% hubs, "8-Gene Consensus Hub", "RF Top Candidate"),
         gene = factor(gene, levels = rev(gene)))

p5b <- ggplot(rf_top, aes(x = MeanDecreaseGini, y = gene, fill = is_consensus)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("8-Gene Consensus Hub" = "#D95F02", "RF Top Candidate" = "grey72")) +
  labs(title = "ML Cross-Selection (LASSO + RF + SVM)", x = "Random Forest MeanDecreaseGini", y = NULL, fill = NULL) +
  theme_pub(9.5) + theme(legend.position = c(0.68, 0.22))

# Multi-cohort ROC curves from GSE30528 & GSE30529 (unified gene colors + locked 8-gene model)
c96804 <- readRDS("data/bulk/GSE96804_cleaned.rds")
c30528 <- readRDS("data/bulk/GSE30528_cleaned.rds")
c30529 <- readRDS("data/bulk/GSE30529_cleaned.rds")

common_hubs <- Reduce(intersect, list(hubs, rownames(c96804$expr), rownames(c30528$expr), rownames(c30529$expr)))
set.seed(12345)
cv_ridge <- glmnet::cv.glmnet(scale(t(c96804$expr[common_hubs, , drop = FALSE])), ifelse(c96804$group == "DKD", 1, 0), family = "binomial", alpha = 0, nfolds = 10)

build_roc_df <- function(cohort_obj, cohort_label, genes) {
  rows <- list()
  ann <- character()
  for (g in intersect(genes, rownames(cohort_obj$expr))) {
    r <- roc(cohort_obj$group, as.numeric(cohort_obj$expr[g, ]), quiet = TRUE)
    a <- as.numeric(auc(r))
    rows[[g]] <- data.frame(
      FPR = 1 - r$specificities,
      TPR = r$sensitivities,
      feature = g,
      cohort = cohort_label,
      stringsAsFactors = FALSE
    )
    ann <- c(ann, sprintf("%s: %.3f", g, a))
  }
  prob <- as.numeric(predict(cv_ridge, newx = scale(t(cohort_obj$expr[common_hubs, , drop = FALSE])), s = "lambda.min", type = "response"))
  rmod <- roc(cohort_obj$group, prob, quiet = TRUE)
  amod <- as.numeric(auc(rmod))
  rows[["Locked_8Gene"]] <- data.frame(
    FPR = 1 - rmod$specificities,
    TPR = rmod$sensitivities,
    feature = "8-Gene Locked Model",
    cohort = cohort_label,
    stringsAsFactors = FALSE
  )
  ann <- c(ann, sprintf("8-Gene Model: %.3f", amod))
  list(df = bind_rows(rows), label = paste(ann, collapse = "\n"))
}

r528 <- build_roc_df(c30528, "GSE30528 Glom (n=22)", c("FN1", "LPCAT3", "SLCO2A1"))
r529 <- build_roc_df(c30529, "GSE30529 TubInt (n=22)", c("FN1", "PTGS2", "LRRC8B", "SLCO2A1", "PRKCZ"))
roc_all <- bind_rows(r528$df, r529$df)
roc_ann <- data.frame(
  cohort = c("GSE30528 Glom (n=22)", "GSE30529 TubInt (n=22)"),
  text = c(r528$label, r529$label)
)
roc_cols <- c(
  "FN1" = "#E41A1C", "LPCAT3" = "#1B9E77", "PTGS2" = "#377EB8",
  "LRRC8B" = "#984EA3", "SLCO2A1" = "#FF7F00", "PRKCZ" = "#A65628",
  "8-Gene Locked Model" = "black"
)
roc_all$feature <- factor(roc_all$feature, levels = names(roc_cols))

p5c <- ggplot(roc_all, aes(x = FPR, y = TPR, color = feature, linetype = feature == "8-Gene Locked Model")) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey55") +
  geom_line(linewidth = 0.9) +
  geom_label(data = roc_ann, aes(x = 0.98, y = 0.04, label = text), inherit.aes = FALSE, hjust = 1, vjust = 0, size = 2.7, fill = "white", alpha = 0.88, label.size = 0.25) +
  facet_wrap(~cohort, ncol = 2) +
  scale_color_manual(values = roc_cols) +
  scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed"), guide = "none") +
  labs(title = "External Diagnostic ROC Validation (Single Hubs vs Locked 8-Gene Ridge Model)", x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)", color = "Feature") +
  theme_pub(9.5) + theme(legend.position = "right")

# Nephroseq clinical correlation heatmap (including DKD-specific Ju subcohort)
nq_cor <- read.csv("results/bulk_ml/nephroseq_egfr_proteinuria_correlations.csv", stringsAsFactors = FALSE) %>%
  filter(cohort %in% c("Ju_CKD_TubInt_GSE104954_All", "Ju_DKD_TubInt_GSE104954_DN", "Woroniecka_TubInt_GSE30529", "Woroniecka_Glom_GSE30528", "Schmid_DKD_TubInt_GSE104954")) %>%
  filter(gene %in% c("LPCAT3", "SLCO2A1", "PRKCZ", "LRRC8B", "PTGS2", "CPT1A", "PPARGC1A", "FN1", "ALOX5", "ACSL4", "CDKN1A", "VCAM1", "RORA", "PTGER3", "VDR")) %>%
  mutate(
    cohort_short = factor(case_when(
      cohort == "Ju_CKD_TubInt_GSE104954_All" ~ "Ju CKD eGFR\n(n=184)",
      cohort == "Ju_DKD_TubInt_GSE104954_DN" ~ "Ju DN eGFR\n(n=17)",
      cohort == "Woroniecka_TubInt_GSE30529" ~ "GSE30529 Tub\n(n=22)",
      cohort == "Woroniecka_Glom_GSE30528" ~ "GSE30528 Glom\n(n=22)",
      cohort == "Schmid_DKD_TubInt_GSE104954" ~ "Schmid Prot.\n(n=14)"
    ), levels = c("Ju CKD eGFR\n(n=184)", "Ju DN eGFR\n(n=17)", "GSE30529 Tub\n(n=22)", "GSE30528 Glom\n(n=22)", "Schmid Prot.\n(n=14)")),
    star = ifelse(fdr < 0.01, "**", ifelse(fdr < 0.05, "*", ifelse(p_value < 0.05, "+", "")))
  )

p5d <- ggplot(nq_cor, aes(x = cohort_short, y = factor(gene, levels = rev(c("ALOX5", "VCAM1", "FN1", "CDKN1A", "ACSL4", "PTGS2", "SLCO2A1", "LPCAT3", "LRRC8B", "PRKCZ", "CPT1A", "PPARGC1A", "RORA", "PTGER3", "VDR"))), fill = rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f%s", rho, star)), size = 2.65, color = "black") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.8, 0.8)) +
  labs(title = "Nephroseq Clinical Associations (eGFR & Proteinuria)", subtitle = "** FDR<0.01 | * FDR<0.05 | + nominal p<0.05", x = NULL, y = NULL, fill = "Spearman rho") +
  theme_pub(9.5) + theme(axis.text.x = element_text(angle = 22, hjust = 1, size = 8.2))

fig5 <- (p5a | p5b | p5d) / p5c +
  plot_layout(heights = c(1.12, 0.92), widths = c(0.95, 1.0, 1.45)) +
  plot_annotation(tag_levels = "A", theme = theme(plot.tag = element_text(face = "bold", size = 13)))
save_pub_fig(fig5, "Figure5_Bulk_ML_and_Nephroseq_Clinical", 15.8, 10.8)

message("=== Completed R publication figures 1, 2, 4, 5 successfully! ===")
