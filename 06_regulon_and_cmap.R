# ==============================================================================
# 06_regulon_and_cmap.R
# 作用 (Figure 6 Part A)：
#   1) 利用 GSE195460 自带的多组学 snATAC-seq 数据（Signac + chromVAR + JASPAR2020）
#      解析枢纽基因启动子/增强子区的开放染色质峰与上游转录因子 (TF) Motif 富集
#      （若本地未下载 ATAC 数据，则自动使用 decoupleR + CollecTRI 转录调控网络推断 TF 活性）
#   2) 基于 PT_Injured vs PT_Healthy 差异表达基因，导出符合 CMap / L1000CDS2 规范的
#      Up/Down 特征基因清单，用于反向预测可逆转“脂质重编程-衰老”表型的小分子药物
# 运行：Rscript 06_regulon_and_cmap.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
})

dir.create("results/regulon_drug", recursive = TRUE, showWarnings = FALSE)

seu <- readRDS("data/processed/dkd_scored_seurat.rds")
DefaultAssay(seu) <- "RNA"

hub_csv <- "results/bulk_ml/final_ml_hub_genes.csv"
hub_genes <- if (file.exists(hub_csv)) {
  read.csv(hub_csv)$hub_gene
} else {
  intersect(c("LPCAT3", "ACSL4", "CD36", "PPARG", "PINK1", "CDKN1A", "VCAM1"), rownames(seu))
}
message(">>> 目标枢纽基因: ", paste(hub_genes, collapse = ", "))

# ------------------------------------------------------------------------------
# Part 1A: GSE195460 snATAC-seq 上游染色质开放性与 Motif 解析（Signac 流程）
# ------------------------------------------------------------------------------
atac_h5 <- list.files("data/raw/GSE195460", pattern = "atac.*\\.h5$|peak.*\\.h5$", full.names = TRUE, recursive = TRUE)
frag_files <- list.files("data/raw/GSE195460", pattern = "fragments\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)

if (length(atac_h5) > 0 && requireNamespace("Signac", quietly = TRUE) &&
    requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE)) {
  library(Signac)
  library(EnsDb.Hsapiens.v86)
  library(GenomicRanges)

  message(">>> 检测到 GSE195460 snATAC-seq 文件，正在构建 Signac ATAC 分析流程...")
  counts_atac <- Read10X_h5(atac_h5[1])
  if (is.list(counts_atac) && "Peaks" %in% names(counts_atac)) {
    counts_atac <- counts_atac[["Peaks"]]
  }
  chrom_assay <- CreateChromatinAssay(
    counts = counts_atac,
    sep = c(":", "-"),
    fragments = if (length(frag_files) > 0) frag_files[1] else NULL,
    min.cells = 10,
    min.features = 200
  )
  atac_obj <- CreateSeuratObject(counts = chrom_assay, assay = "ATAC")
  annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
  seqlevelsStyle(annotations) <- "UCSC"
  Annotation(atac_obj) <- annotations

  atac_obj <- RunTFIDF(atac_obj) %>%
    FindTopFeatures(min.cutoff = "q0") %>%
    RunSVD() %>%
    RunUMAP(reduction = "lsi", dims = 2:30)

  # 若存在 JASPAR2020 与 chromVAR，计算上游 TF Motif 活性并关联枢纽基因启动子峰
  if (requireNamespace("chromVAR", quietly = TRUE) &&
      requireNamespace("JASPAR2020", quietly = TRUE) &&
      requireNamespace("TFBSTools", quietly = TRUE) &&
      requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
    library(JASPAR2020)
    library(TFBSTools)
    library(BSgenome.Hsapiens.UCSC.hg38)
    pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
    atac_obj <- AddMotifs(atac_obj, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)
    atac_obj <- RunChromVAR(atac_obj, genome = BSgenome.Hsapiens.UCSC.hg38)
    saveRDS(atac_obj, "data/processed/gse195460_snatac_chromvar.rds")
    message(">>> snATAC-seq chromVAR Motif 活性计算完成！")
  }
} else {
  message(">>> 未检测到本地 snATAC 文件或 Signac/JASPAR 注释包，改用基于 RNA 的上游 TF 调控网络推断...")
}

# ------------------------------------------------------------------------------
# Part 1B: 基于单细胞 RNA 的上游转录因子 (TF) 活性推断 (decoupleR / CollecTRI)
# ------------------------------------------------------------------------------
if (requireNamespace("decoupleR", quietly = TRUE)) {
  library(decoupleR)
  message(">>> 使用 decoupleR + CollecTRI 推断 PT_Injured vs PT_Healthy 上游调控 TF...")
  pt_sub <- subset(seu, subset = cell_type %in% c("PT_Healthy", "PT_Injured"))
  if (ncol(pt_sub) >= 50) {
    net <- get_collectri(organism = "human", split_complexes = FALSE)
    mat <- as.matrix(GetAssayData(pt_sub, layer = "data"))
    acts <- run_ulm(mat = mat, net = net, .source = "source", .target = "target", .mor = "mor", minsize = 5)
    pt_sub[["tfsulm"]] <- acts %>%
      tidyr::pivot_wider(id_cols = "source", names_from = "condition", values_from = "score") %>%
      tibble::column_to_rownames("source") %>%
      CreateAssayObject()
    DefaultAssay(pt_sub) <- "tfsulm"
    Idents(pt_sub) <- "cell_type"
    tf_diff <- FindMarkers(pt_sub, ident.1 = "PT_Injured", ident.2 = "PT_Healthy", logfc.threshold = 0.1)
    write.csv(tf_diff, "results/regulon_drug/pt_injured_tf_activity_diff.csv")

    # 筛选直接调控 Figure 5 枢纽基因的差异 TF
    hub_tf_links <- net %>% filter(target %in% hub_genes & source %in% rownames(tf_diff))
    write.csv(hub_tf_links, "results/regulon_drug/hub_gene_upstream_tf_links.csv", row.names = FALSE)
    message(">>> 上游 TF 调控结果已保存至 results/regulon_drug/")
  }
} else {
  message(">>> 提示：未安装 decoupleR，可通过 BiocManager::install('decoupleR') 启用 TF Regulon 推断。")
}

# ------------------------------------------------------------------------------
# Part 2: 导出 CMap / L1000CDS2 小分子药物重定位特征基因集
# ------------------------------------------------------------------------------
message(">>> 提取 PT 损伤-衰老表型特征基因用于 CMap 药物筛选...")
if (all(c("PT_Injured", "PT_Healthy") %in% unique(seu$cell_type))) {
  Idents(seu) <- "cell_type"
  deg_pt <- FindMarkers(seu, ident.1 = "PT_Injured", ident.2 = "PT_Healthy", min.pct = 0.1, logfc.threshold = 0.25)
} else {
  Idents(seu) <- "condition"
  deg_pt <- FindMarkers(seu, ident.1 = "DKD", ident.2 = "Control", min.pct = 0.1, logfc.threshold = 0.25)
}

deg_pt$gene <- rownames(deg_pt)
up_genes <- deg_pt %>% filter(p_val_adj < 0.05 & avg_log2FC > 0.25) %>% arrange(desc(avg_log2FC)) %>% head(150) %>% pull(gene)
dn_genes <- deg_pt %>% filter(p_val_adj < 0.05 & avg_log2FC < -0.25) %>% arrange(avg_log2FC) %>% head(150) %>% pull(gene)

write.table(up_genes, "results/regulon_drug/cmap_up_150_genes.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(dn_genes, "results/regulon_drug/cmap_down_150_genes.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
message(">>> 已导出 CMap 检索基因清单: Up (", length(up_genes), ") / Down (", length(dn_genes), ") -> results/regulon_drug/")
