# ==============================================================================
# 02_scMetabolism_SenMayo.R
# 作用：
#   1) 映射细胞注释（区分健康 PT 与损伤/脂质重编程 PT）
#   2) 用 scMetabolism 计算单细胞脂肪酸/花生四烯酸/氧化磷酸化代谢活性
#   3) 用 MSigDB SAUL_SEN_MAYO (125 基因) 计算衰老评分，并检验 LPCAT3/PPARG/PINK1 等核心基因
#   4) 导出规范的 MatrixMarket + metadata 文件，供 Python MEBOCOST 无缝读取
# 运行：conda activate r_dkd && Rscript 02_scMetabolism_SenMayo.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(scMetabolism)
  library(msigdbr)
  library(dplyr)
  library(ggplot2)
  library(Matrix)
})

dir.create("results/metabolism_senescence", recursive = TRUE, showWarnings = FALSE)
dir.create("data/for_mebocost", recursive = TRUE, showWarnings = FALSE)

seu <- readRDS("data/processed/dkd_integrated_seurat.rds")
DefaultAssay(seu) <- "RNA"

# ------------------------------------------------------------------------------
# Step 1: 细胞注释映射（已依据 GSE131882 Marker 气泡图与 FindAllMarkers 结果核对）
# ------------------------------------------------------------------------------
gse131882_cluster_map <- c(
  "0"  = "PT_Healthy",
  "1"  = "PC",
  "2"  = "LOH",
  "3"  = "DCT",
  "4"  = "PT_Healthy",
  "5"  = "IC_A",
  "6"  = "CNT",
  "7"  = "PT_Injured",
  "8"  = "LOH",
  "9"  = "PEC",
  "10" = "Podocyte",
  "11" = "Endothelial",
  "12" = "IC_B",
  "13" = "Endothelial",
  "14" = "Mesangial_VSMC",
  "15" = "Fibroblast",
  "16" = "Immune_B",
  "17" = "Immune_T",
  "18" = "PC",
  "19" = "LOH"
)

if (!"cell_type" %in% colnames(seu@meta.data)) {
  cl_chr <- as.character(seu$seurat_clusters)
  if (all(unique(seu$dataset) == "GSE131882") && all(unique(cl_chr) %in% names(gse131882_cluster_map))) {
    message(">>> 应用已核验的 GSE131882 20 个聚类 -> 肾脏细胞类型映射...")
    seu$cell_type <- unname(gse131882_cluster_map[cl_chr])
  } else {
    message(">>> 提示：多队列或自定义聚类模式，暂标记为 Cluster_*，请运行 02b 辅助注释或手动写入映射表。")
    seu$cell_type <- paste0("Cluster_", seu$seurat_clusters)
  }
}
print(table(seu$cell_type, seu$condition))

# ------------------------------------------------------------------------------
# Step 2: scMetabolism 计算单细胞代谢通路活性 (KEGG & REACTOME)
# ------------------------------------------------------------------------------
message(">>> 运行 scMetabolism (AUCell 算法, KEGG 85 条通路)...")
# 兼容 Seurat v5 Assay5 + 按细胞分块运行避免单机 16GB 内存溢出
# 注：AUCell 逐细胞独立排序打分，分块合并在数学上与全量运行完全等价
metab_cache <- "data/processed/scmetabolism_kegg_scores.rds"
if (file.exists(metab_cache)) {
  message("    读取已缓存的 scMetabolism KEGG 评分矩阵: ", metab_cache)
  metab_combined <- readRDS(metab_cache)[, colnames(seu), drop = FALSE]
} else {
  n_cores <- ifelse(.Platform$OS.type == "windows", 1L, 4L)
  seu_rna_only <- DietSeurat(seu, assays = "RNA", layers = c("counts", "data"))
  if (inherits(seu_rna_only[["RNA"]], "Assay5")) {
    seu_rna_only <- JoinLayers(seu_rna_only)
    seu_rna_only[["RNA"]] <- as(seu_rna_only[["RNA"]], Class = "Assay")
  }

  all_cells <- colnames(seu_rna_only)
  chunk_size <- 5000L
  cell_chunks <- split(all_cells, ceiling(seq_along(all_cells) / chunk_size))
  message("    分 ", length(cell_chunks), " 批运行 AUCell 代谢评分（每批最多 ", chunk_size, " 细胞）...")

  metab_score_list <- lapply(seq_along(cell_chunks), function(i) {
    message("    -> 正在计算批次 ", i, "/", length(cell_chunks), " (", length(cell_chunks[[i]]), " cells)...")
    sub_obj <- subset(seu_rna_only, cells = cell_chunks[[i]])
    sub_obj <- sc.metabolism.Seurat(
      obj = sub_obj,
      method = "AUCell",
      imputation = FALSE,
      ncores = n_cores,
      metabolism.type = "KEGG"
    )
    sc_mat <- as.matrix(sub_obj@assays$METABOLISM$score)
    rm(sub_obj); gc()
    return(sc_mat)
  })

  metab_combined <- do.call(cbind, metab_score_list)[, colnames(seu), drop = FALSE]
  saveRDS(metab_combined, metab_cache)
  rm(seu_rna_only, metab_score_list); gc()
}

# 兼容 Seurat v5 存储 METABOLISM assay
metab_assay <- SeuratObject::CreateAssay5Object(data = metab_combined)
metab_assay$score <- metab_combined
seu[["METABOLISM"]] <- metab_assay
metab_mat <- seu@assays$METABOLISM$score
# 查看与脂质、花生四烯酸及线粒体能量代谢高度相关的通路名称
lipid_mito_pathways <- rownames(metab_mat)[grepl(
  "Fatty acid|Arachidonic|Lipid|Glycerophospholipid|Oxidative phosphorylation|Citrate cycle",
  rownames(metab_mat),
  ignore.case = TRUE
)]
message(">>> 匹配到的核心脂质/线粒体 KEGG 通路:")
print(lipid_mito_pathways)

# 把核心通路评分写入 meta.data 便于相关性分析与画图
for (pw in lipid_mito_pathways) {
  clean_name <- paste0("Metab_", gsub("[^A-Za-z0-9]+", "_", pw))
  seu[[clean_name]] <- as.numeric(metab_mat[pw, colnames(seu)])
}

# ------------------------------------------------------------------------------
# Step 3: SenMayo (SAUL_SEN_MAYO, 125 基因) 衰老评分与关键轴基因评估
# ------------------------------------------------------------------------------
message(">>> 加载 MSigDB SAUL_SEN_MAYO (125 基因) 衰老基因集...")
gmt_path <- "data/genesets/SAUL_SEN_MAYO.gmt"
dir.create(dirname(gmt_path), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(gmt_path)) {
  tryCatch({
    download.file(
      url = "https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=SAUL_SEN_MAYO&fileType=gmt",
      destfile = gmt_path,
      quiet = TRUE
    )
  }, error = function(e) NULL)
}

if (file.exists(gmt_path) && file.size(gmt_path) > 100) {
  gmt_fields <- strsplit(readLines(gmt_path, warn = FALSE)[1], "\t")[[1]]
  senmayo_genes <- unique(gmt_fields[-c(1, 2)])
} else {
  msig_args <- names(formals(msigdbr))
  if ("collection" %in% msig_args) {
    senmayo_df <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP") %>%
      filter(gs_name == "SAUL_SEN_MAYO")
  } else {
    senmayo_df <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CGP") %>%
      filter(gs_name == "SAUL_SEN_MAYO")
  }
  senmayo_genes <- unique(senmayo_df$gene_symbol)
}
senmayo_genes <- intersect(senmayo_genes, rownames(seu))
message("    SenMayo 基因集命中数量: ", length(senmayo_genes))

seu <- AddModuleScore(
  object = seu,
  features = list(SenMayo = senmayo_genes),
  name = "SenMayo_Score"
)
# Seurat 会命名为 SenMayo_Score1，重命名方便后续使用
seu$SenMayo_Score <- seu$SenMayo_Score1
seu$SenMayo_Score1 <- NULL

# 额外构建：线粒体损伤/自噬与脂质过氧化靶标打分（呼应原范文核心分子）
lpo_genes <- intersect(c("LPCAT3", "ACSL4", "ALOX15", "ALOX5", "PTGS2", "CD36", "FABP4", "PPARG"), rownames(seu))
mito_genes <- intersect(c("PINK1", "PRKN", "TFAM", "PPARGC1A", "SOD2"), rownames(seu))

if (length(lpo_genes) >= 3) {
  seu <- AddModuleScore(seu, features = list(LPO = lpo_genes), name = "Lipid_Perox_Score")
  seu$Lipid_Perox_Score <- seu$Lipid_Perox_Score1
  seu$Lipid_Perox_Score1 <- NULL
}
if (length(mito_genes) >= 3) {
  seu <- AddModuleScore(seu, features = list(Mito = mito_genes), name = "Mito_Homeo_Score")
  seu$Mito_Homeo_Score <- seu$Mito_Homeo_Score1
  seu$Mito_Homeo_Score1 <- NULL
}

# 核心通路与衰老评分气泡/小提琴图
metab_plot_feats <- na.omit(grep("^Metab_.*(Fatty_acid|Arachidonic|Oxidative)", colnames(seu@meta.data), value = TRUE)[1:2])
p_sen <- VlnPlot(
  seu,
  features = c("SenMayo_Score", metab_plot_feats),
  group.by = "cell_type",
  split.by = "condition",
  pt.size = 0
)
ggsave("results/metabolism_senescence/01_senmayo_vs_metabolism.pdf", p_sen, width = 14, height = 6)

# 保存更新后的 Seurat 对象
saveRDS(seu, "data/processed/dkd_scored_seurat.rds")

# ------------------------------------------------------------------------------
# Step 4: 导出无损格式供 Python (Scanpy / MEBOCOST) 读取
# 说明：使用 MatrixMarket + CSV 导出可完全避免 Seurat v5 与 SeuratDisk 的 HDF5 兼容报错
# ------------------------------------------------------------------------------
message(">>> 正在导出归一化矩阵与元数据至 data/for_mebocost/ ...")
norm_mat <- GetAssayData(seu, assay = "RNA", layer = "data")

writeMM(norm_mat, file = "data/for_mebocost/matrix.mtx")
write.table(
  data.frame(gene = rownames(norm_mat)),
  file = "data/for_mebocost/genes.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)
write.table(
  data.frame(barcode = colnames(norm_mat)),
  file = "data/for_mebocost/barcodes.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)
write.csv(seu@meta.data, file = "data/for_mebocost/metadata.csv", quote = TRUE)

message(">>> 导出完成！接下来请激活 Python 环境执行: conda activate mebocost && python 03_run_mebocost.py")
