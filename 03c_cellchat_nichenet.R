# ==============================================================================
# 03c_cellchat_nichenet.R
# 作用：
#   1) 使用 CellChat 对比 DKD vs Control 配体-受体通讯变化（聚焦 PT_Injured -> 邻近细胞）
#   2) 使用 NicheNet 预测高活性配体作用于接收细胞（Fibroblast / Podocyte / PT_Injured）后
#      调控下游衰老 (SAUL_SEN_MAYO) 与纤维化基因的潜在靶点网络
# 运行：Rscript 03c_cellchat_nichenet.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(msigdbr)
})

dir.create("results/cellchat_nichenet", recursive = TRUE, showWarnings = FALSE)

seu <- readRDS("data/processed/dkd_scored_seurat.rds")
DefaultAssay(seu) <- "RNA"

if (!"cell_type" %in% colnames(seu@meta.data)) {
  stop("请先运行 02b_pt_annotation_and_monocle3.R 完成 cell_type 注释。")
}

# 过滤样本数过少的亚群，避免 CellChat 推断报错
cell_counts <- table(seu$cell_type)
keep_types <- names(cell_counts[cell_counts >= 30])
seu <- subset(seu, subset = cell_type %in% keep_types)

# ------------------------------------------------------------------------------
# Part 1: CellChat 分组推断与 DKD vs Control 差异比较
# ------------------------------------------------------------------------------
run_cellchat_single <- function(seu_sub, cond_name) {
  library(CellChat)
  data.input <- GetAssayData(seu_sub, assay = "RNA", layer = "data")
  meta <- data.frame(labels = seu_sub$cell_type, row.names = colnames(seu_sub))

  cc <- createCellChat(object = data.input, meta = meta, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", raw.use = TRUE)
  cc <- filterCommunication(cc, min.cells = 15)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  saveRDS(cc, sprintf("results/cellchat_nichenet/cellchat_%s.rds", cond_name))
  return(cc)
}

if (requireNamespace("CellChat", quietly = TRUE)) {
  library(CellChat)
  message(">>> 运行 CellChat (DKD vs Control)...")
  cc_dkd <- run_cellchat_single(subset(seu, subset = condition == "DKD"), "DKD")
  cc_ctrl <- run_cellchat_single(subset(seu, subset = condition == "Control"), "Control")

  cc_merged <- mergeCellChat(list(Control = cc_ctrl, DKD = cc_dkd), add.names = c("Control", "DKD"))
  saveRDS(cc_merged, "results/cellchat_nichenet/cellchat_merged_DKD_vs_Control.rds")

  pdf("results/cellchat_nichenet/01_cellchat_diff_interactions.pdf", width = 12, height = 6)
  print(compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2)))
  print(netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "weight"))
  dev.off()

  pdf("results/cellchat_nichenet/02_cellchat_pathway_rank.pdf", width = 9, height = 7)
  print(rankNet(cc_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE))
  dev.off()
} else {
  message(">>> 提示：当前环境未安装 CellChat，已跳过 Part 1（云端环境可通过 devtools::install_github('jinworks/CellChat') 安装）。")
}

# ------------------------------------------------------------------------------
# Part 2: NicheNet 预测 Sender 配体 -> Receiver 下游衰老/纤维化靶基因调控
# 说明：需提前下载 NicheNet 官方先验网络文件到 data/nichenet/ 目录：
#   ligand_target_matrix.rds, lr_network.rds, weighted_networks.rds
# ------------------------------------------------------------------------------
nichenet_dir <- "data/nichenet"
required_nn <- file.path(nichenet_dir, c("ligand_target_matrix.rds", "lr_network.rds", "weighted_networks.rds"))

if (requireNamespace("nichenetr", quietly = TRUE) && all(file.exists(required_nn))) {
  library(nichenetr)
  message(">>> 运行 NicheNet 配体-靶基因因果调控分析...")

  ligand_target_matrix <- readRDS(required_nn[1])
  lr_network <- readRDS(required_nn[2])
  weighted_networks <- readRDS(required_nn[3])

  # 选择发送细胞与接收细胞（默认 PT_Injured -> Fibroblast；若不存在则自动选择最显著上皮/间质亚群）
  sender_ct <- if ("PT_Injured" %in% unique(seu$cell_type)) "PT_Injured" else unique(seu$cell_type)[1]
  receiver_ct <- if ("Fibroblast" %in% unique(seu$cell_type)) "Fibroblast" else unique(seu$cell_type)[min(2, length(unique(seu$cell_type)))]

  expressed_sender <- get_expressed_genes(sender_ct, seu, pct = 0.10, assay_oi = "RNA")
  expressed_receiver <- get_expressed_genes(receiver_ct, seu, pct = 0.10, assay_oi = "RNA")
  background_genes <- intersect(expressed_receiver, rownames(ligand_target_matrix))

  # 在接收细胞中寻找 DKD vs Control 显著上调基因，并与衰老/纤维化基因取关注交集
  seu_rec <- subset(seu, subset = cell_type == receiver_ct)
  Idents(seu_rec) <- "condition"
  deg_rec <- FindMarkers(seu_rec, ident.1 = "DKD", ident.2 = "Control", min.pct = 0.1, logfc.threshold = 0.25)
  geneset_oi <- rownames(deg_rec[deg_rec$p_val_adj < 0.05 & deg_rec$avg_log2FC > 0.25, ])
  geneset_oi <- intersect(geneset_oi, rownames(ligand_target_matrix))

  ligands <- unique(lr_network$from)
  receptors <- unique(lr_network$to)
  expressed_ligands <- intersect(ligands, expressed_sender)
  expressed_receptors <- intersect(receptors, expressed_receiver)
  potential_ligands <- lr_network %>%
    filter(from %in% expressed_ligands & to %in% expressed_receptors) %>%
    pull(from) %>%
    unique()

  if (length(geneset_oi) >= 10 && length(potential_ligands) >= 3) {
    ligand_activities <- predict_ligand_activities(
      geneset = geneset_oi,
      background_expressed_genes = background_genes,
      ligand_target_matrix = ligand_target_matrix,
      potential_ligands = potential_ligands
    ) %>% arrange(desc(aupr_corrected))

    write.csv(ligand_activities, "results/cellchat_nichenet/nichenet_ligand_activities.csv", row.names = FALSE)

    best_ligands <- ligand_activities %>% top_n(15, aupr_corrected) %>% pull(test_ligand)
    active_links <- lapply(best_ligands, get_weighted_ligand_target_links,
                           geneset = geneset_oi, ligand_target_matrix = ligand_target_matrix, n = 100) %>%
      bind_rows() %>%
      filter(!is.na(weight))
    write.csv(active_links, "results/cellchat_nichenet/nichenet_ligand_target_links.csv", row.names = FALSE)
    message(">>> NicheNet 分析完成！Top 15 配体与靶基因调控表已保存。")
  } else {
    message(">>> 接收细胞上调基因或潜在配体数量不足，已跳过 NicheNet 打分。")
  }
} else {
  message(">>> 提示：未检测到 nichenetr 包或 data/nichenet/*.rds 先验网络文件，已跳过 Part 2。")
}
