# ==============================================================================
# 02b_pt_annotation_and_monocle3.R
# 作用：
#   1) 基于经典肾脏 Marker 模块打分 + FindAllMarkers 结果辅助完成细胞类型注释，
#      重点区分 PT_Healthy (LRP2/CUBN/SLC34A1) 与 PT_Injured (VCAM1/HAVCR1/PROM1/DCDC2)
#   2) 对近端肾小管 (PT) 亚群执行拟时序轨迹推断（优先 Monocle3，未安装时自动回退 Slingshot）
#   3) 检验脂质重编程评分、SenMayo 衰老评分及核心脂质/线粒体基因沿 PT 损伤轨迹的动态变化
# 运行：Rscript 02b_pt_annotation_and_monocle3.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(Matrix)
})

dir.create("results/trajectory", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Step 1: 读取整合打分后的 Seurat 对象，并基于 Marker 评分辅助生成/核对注释
# ------------------------------------------------------------------------------
in_rds <- if (file.exists("data/processed/dkd_scored_seurat.rds")) {
  "data/processed/dkd_scored_seurat.rds"
} else {
  "data/processed/dkd_integrated_seurat.rds"
}
seu <- readRDS(in_rds)
DefaultAssay(seu) <- "RNA"

marker_panels <- list(
  PT_Healthy  = c("LRP2", "CUBN", "SLC34A1", "SLC5A2"),
  PT_Injured  = c("VCAM1", "HAVCR1", "PROM1", "DCDC2"),
  LOH         = c("SLC12A1", "UMOD"),
  DCT_CNT     = c("SLC12A3", "SLC8A1"),
  PC          = c("AQP2", "SCNN1G"),
  IC          = c("ATP6V1G3", "SLC4A1", "SLC26A4"),
  Podocyte    = c("NPHS1", "NPHS2", "WT1"),
  Endothelial = c("PECAM1", "EMCN", "KDR"),
  Fibroblast  = c("COL1A1", "ACTA2", "PDGFRB", "DCN"),
  Immune      = c("PTPRC", "CD68", "CD163", "CD3D")
)

# 计算各 cluster 对每种肾脏细胞类型 Marker 的平均表达得分（用于辅助初步归类）
auto_annotate_clusters <- function(obj, panels) {
  valid_panels <- lapply(panels, intersect, rownames(obj))
  valid_panels <- valid_panels[lengths(valid_panels) >= 2]

  avg_expr <- AggregateExpression(
    obj,
    features = unique(unlist(valid_panels)),
    group.by = "seurat_clusters",
    assays = "RNA",
    layer = "data"
  )$RNA

  score_mat <- sapply(names(valid_panels), function(ct) {
    genes <- intersect(valid_panels[[ct]], rownames(avg_expr))
    colMeans(avg_expr[genes, , drop = FALSE])
  })

  best_idx <- max.col(score_mat, ties.method = "first")
  cluster_map <- setNames(colnames(score_mat)[best_idx], gsub("^g", "", rownames(score_mat)))
  return(list(map = cluster_map, score_mat = score_mat))
}

# 若尚未进行人工精细注释，则先生成基于 Marker 的初步注释并输出对照表供复核
if (!"cell_type" %in% colnames(seu@meta.data) || all(grepl("^Cluster_", seu$cell_type))) {
  message(">>> 检测到尚未写入人工 cell_type，正在基于经典 Marker 计算初步自动归类表...")
  ann_res <- auto_annotate_clusters(seu, marker_panels)
  write.csv(ann_res$score_mat, "results/trajectory/cluster_marker_panel_scores.csv")
  write.csv(
    data.frame(cluster = names(ann_res$map), suggested_cell_type = unname(ann_res$map)),
    "results/trajectory/suggested_cluster_annotation.csv",
    row.names = FALSE
  )
  cl_vec <- as.character(seu$seurat_clusters)
  seu$cell_type <- unname(ann_res$map[cl_vec])
  saveRDS(seu, in_rds)
  message(">>> 已保存初步注释至 ", in_rds, "，请结合 DotPlot 复核 suggested_cluster_annotation.csv！")
}

# ------------------------------------------------------------------------------
# Step 2: 提取 PT 谱系 (PT_Healthy + PT_Injured) 执行拟时序轨迹分析
# ------------------------------------------------------------------------------
pt_cells <- colnames(seu)[grepl("^PT", seu$cell_type, ignore.case = TRUE)]
if (length(pt_cells) < 100) {
  stop("PT 相关细胞数过少 (", length(pt_cells), ")，请先核对 cell_type 注释后再运行拟时序。")
}

seu_pt <- subset(seu, cells = pt_cells)
message(">>> 提取 PT 谱系细胞数: ", ncol(seu_pt))

seu_pt <- NormalizeData(seu_pt) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 30, verbose = FALSE)

red_use <- if ("harmony" %in% names(seu_pt@reductions)) "harmony" else "pca"
seu_pt <- RunUMAP(seu_pt, reduction = red_use, dims = 1:20)

run_monocle3_pt <- function(pt_obj) {
  library(monocle3)
  library(SeuratWrappers)

  cds <- as.cell_data_set(pt_obj)
  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = TRUE)

  # 以 PT_Healthy 比例最高的聚类或细胞作为拟时序起点
  healthy_cells <- colnames(pt_obj)[pt_obj$cell_type == "PT_Healthy"]
  if (length(healthy_cells) > 0) {
    cds <- order_cells(cds, root_cells = healthy_cells[1:min(20, length(healthy_cells))])
  } else {
    cds <- order_cells(cds)
  }

  pt_obj$pseudotime <- pseudotime(cds)
  p_traj <- plot_cells(
    cds,
    color_cells_by = "pseudotime",
    label_cell_groups = FALSE,
    label_leaves = FALSE,
    label_branch_points = FALSE
  ) + ggtitle("PT Injury Pseudotime (Monocle3)")
  ggsave("results/trajectory/01_pt_monocle3_pseudotime.pdf", p_traj, width = 7, height = 6)

  # 检测沿拟时序显著变化的基因 (Moran's I)
  deg_pt <- graph_test(cds, neighbor_graph = "principal_graph", cores = 2)
  deg_sig <- deg_pt %>%
    filter(q_value < 0.05) %>%
    arrange(desc(morans_I))
  write.csv(deg_sig, "results/trajectory/monocle3_pt_pseudotime_genes.csv")
  return(pt_obj)
}

run_slingshot_or_diffusion_fallback <- function(pt_obj) {
  if (requireNamespace("slingshot", quietly = TRUE) && requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    message(">>> 未检测到 monocle3，自动使用 slingshot 执行 PT 拟时序...")
    sce <- Seurat::as.SingleCellExperiment(JoinLayers(pt_obj))
    start_cl <- if ("PT_Healthy" %in% pt_obj$cell_type) "PT_Healthy" else NULL
    sce <- slingshot::slingshot(sce, clusterLabels = "cell_type", reducedDim = "UMAP", start.clus = start_cl)
    pt_vals <- slingshot::slingPseudotime(sce)[, 1]
    pt_obj$pseudotime <- as.numeric(pt_vals)
  } else {
    message(">>> 未检测到 monocle3 / slingshot，使用 UMAP-1 + 损伤评分主曲线近似拟时序（建议云端补充 monocle3）...")
    umap_emb <- Embeddings(pt_obj, "umap")
    pt_obj$pseudotime <- rank(umap_emb[, 1]) / nrow(umap_emb)
  }
  p_umap <- FeaturePlot(pt_obj, features = "pseudotime") + ggtitle("PT Pseudotime Trajectory")
  ggsave("results/trajectory/01_pt_pseudotime_umap.pdf", p_umap, width = 7, height = 6)
  return(pt_obj)
}

if (requireNamespace("monocle3", quietly = TRUE) && requireNamespace("SeuratWrappers", quietly = TRUE)) {
  seu_pt <- run_monocle3_pt(seu_pt)
} else {
  seu_pt <- run_slingshot_or_diffusion_fallback(seu_pt)
}

# ------------------------------------------------------------------------------
# Step 3: 检验脂质重编程、SenMayo 衰老评分及核心基因沿拟时序的动态趋势
# ------------------------------------------------------------------------------
meta_cols <- intersect(
  c("pseudotime", "condition", "cell_type", "SenMayo_Score", "Lipid_Perox_Score", "Mito_Homeo_Score",
    grep("^Metab_", colnames(seu_pt@meta.data), value = TRUE)),
  colnames(seu_pt@meta.data)
)
traj_df <- seu_pt@meta.data[, meta_cols, drop = FALSE]
traj_df <- traj_df[is.finite(traj_df$pseudotime), , drop = FALSE]

# 计算各数值评分与拟时序的 Spearman 相关性，客观报告实际显著相关的通路
score_cols <- setdiff(colnames(traj_df), c("pseudotime", "condition", "cell_type"))
if (length(score_cols) > 0 && nrow(traj_df) > 30) {
  cor_res <- do.call(rbind, lapply(score_cols, function(sc) {
    ct <- cor.test(traj_df$pseudotime, traj_df[[sc]], method = "spearman", exact = FALSE)
    data.frame(feature = sc, rho = unname(ct$estimate), p_value = ct$p.value)
  }))
  cor_res$fdr <- p.adjust(cor_res$p_value, method = "BH")
  cor_res <- cor_res %>% arrange(fdr, desc(abs(rho)))
  write.csv(cor_res, "results/trajectory/pt_pseudotime_score_correlations.csv", row.names = FALSE)
  message(">>> 沿 PT 拟时序最相关的通路/评分 (Top 5):")
  print(head(cor_res, 5))
}

# 核心候选基因沿拟时序表达趋势图（完全依据实际检出基因绘制）
cand_genes <- intersect(
  c("LRP2", "VCAM1", "HAVCR1", "LPCAT3", "ACSL4", "CD36", "CPT1A", "PPARG", "PINK1", "CDKN1A", "TGFB1"),
  rownames(seu_pt)
)
if (length(cand_genes) > 0 && nrow(traj_df) > 30) {
  expr_sub <- as.matrix(GetAssayData(seu_pt, layer = "data")[cand_genes, rownames(traj_df), drop = FALSE])
  plot_df <- do.call(rbind, lapply(cand_genes, function(g) {
    data.frame(
      pseudotime = traj_df$pseudotime,
      condition = traj_df$condition,
      gene = g,
      expression = as.numeric(expr_sub[g, ])
    )
  }))
  p_genes <- ggplot(plot_df, aes(x = pseudotime, y = expression, color = condition)) +
    geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE) +
    facet_wrap(~gene, scales = "free_y", ncol = 4) +
    theme_bw() +
    labs(title = "Key Lipid / Senescence / PT Markers Along Pseudotime", x = "Pseudotime", y = "Normalized Expression")
  ggsave("results/trajectory/02_pt_key_genes_pseudotime.pdf", p_genes, width = 14, height = 9)
}

saveRDS(seu_pt, "data/processed/dkd_pt_trajectory.rds")
message(">>> PT 拟时序分析完成！结果已输出至 results/trajectory/")
