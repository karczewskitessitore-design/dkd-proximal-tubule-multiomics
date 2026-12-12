# ==============================================================================
# 01_fetch_and_qc.R
# 作用：
#   1) 从 GEO 自动下载并核对 GSE131882 (zUMIs rds.gz) 与 GSE195460 (10x h5) 补充文件
#   2) 兼容读取计数矩阵，生成合并前质控指标与单样本过滤
#   3) 执行 Harmony 批次整合与肾脏主要细胞类型/近端小管(PT)亚群初步注释框架
# 运行：conda activate r_dkd && Rscript 01_fetch_and_qc.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(Seurat)
  library(harmony)
  library(dplyr)
  library(ggplot2)
  library(Matrix)
})

# 创建工作目录
dir.create("data/raw/GSE131882", recursive = TRUE, showWarnings = FALSE)
dir.create("data/raw/GSE195460", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)

# 调大下载超时限制（大型 GEO 补充文件需较长时间）
options(timeout = 3600)

# ------------------------------------------------------------------------------
# Step 1: 下载并核对 GEO 补充文件
# ------------------------------------------------------------------------------
fetch_geo_supp <- function(gse_id, target_dir) {
  message(">>> 正在检查/下载 ", gse_id, " 补充文件...")
  existing <- list.files(target_dir, recursive = TRUE)
  if (length(existing) == 0) {
    getGEOSuppFiles(gse_id, makeDirectory = FALSE, baseDir = target_dir)
  } else {
    message("    目录已存在 ", length(existing), " 个文件，跳过重复下载。")
  }
  files <- list.files(target_dir, full.names = TRUE, recursive = TRUE)
  message("    已获取文件清单:")
  print(basename(files))
  return(files)
}

# 队列选择：默认全量跑 GSE131882 + GSE195460；本地轻量试跑可设环境变量 DKD_COHORTS=GSE131882
cohorts_env <- Sys.getenv("DKD_COHORTS", unset = "GSE131882,GSE195460")
selected_cohorts <- trimws(strsplit(cohorts_env, ",")[[1]])
message(">>> 本次启用队列: ", paste(selected_cohorts, collapse = ", "))

files_131882 <- if ("GSE131882" %in% selected_cohorts) fetch_geo_supp("GSE131882", "data/raw/GSE131882") else character(0)
files_195460 <- if ("GSE195460" %in% selected_cohorts) fetch_geo_supp("GSE195460", "data/raw/GSE195460") else character(0)

# 如果有 .tar 打包文件（GEO 常见），自动解压
extract_tar_if_needed <- function(files, out_dir) {
  tar_files <- files[grepl("\\.tar(\\.gz)?$", files, ignore.case = TRUE)]
  for (tf in tar_files) {
    message(">>> 解压归档文件: ", basename(tf))
    untar(tf, exdir = out_dir)
  }
  list.files(out_dir, full.names = TRUE, recursive = TRUE)
}

files_131882 <- extract_tar_if_needed(files_131882, "data/raw/GSE131882")
files_195460 <- extract_tar_if_needed(files_195460, "data/raw/GSE195460")

# ------------------------------------------------------------------------------
# Step 2: 兼容解析 GSE131882 (zUMIs .rds / .rds.gz) 与 GSE195460 (10x .h5)
# ------------------------------------------------------------------------------
read_rds_robust <- function(rds_path) {
  tryCatch({
    readRDS(rds_path)
  }, error = function(e) {
    message("    检测到双层 gzip 压缩 RDS，改用 gzcon(gzfile()) 读取: ", basename(rds_path))
    con <- gzcon(gzfile(rds_path, "rb"))
    on.exit(close(con), add = TRUE)
    readRDS(con)
  })
}

extract_zumis_counts <- function(rds_path) {
  obj <- read_rds_robust(rds_path)
  if (inherits(obj, "Seurat")) {
    return(GetAssayData(obj, layer = "counts"))
  }
  if (is.list(obj) && "umicount" %in% names(obj)) {
    # zUMIs 标准输出结构：snRNA-seq 优先取包含内含子的 inex 计数
    if ("inex" %in% names(obj$umicount) && "all" %in% names(obj$umicount$inex)) {
      return(obj$umicount$inex$all)
    }
    if ("exon" %in% names(obj$umicount) && "all" %in% names(obj$umicount$exon)) {
      return(obj$umicount$exon$all)
    }
  }
  if (inherits(obj, "dgCMatrix") || is.matrix(obj)) {
    return(as(obj, "dgCMatrix"))
  }
  stop("未识别的 RDS 数据结构，请手动 str() 检查: ", rds_path)
}

# 若基因为 Ensembl ID（如 GSE131882 zUMIs），自动转换为 HGNC Gene Symbol 并合并重复行
convert_ensembl_to_symbol <- function(counts_mat) {
  gene_ids <- rownames(counts_mat)
  ens_ratio <- mean(grepl("^ENSG[0-9]+", gene_ids))
  if (ens_ratio < 0.3) {
    return(counts_mat)
  }
  message("    检测到 Ensembl ID（占比 ", round(ens_ratio * 100, 1), "%），正在转换为 Gene Symbol...")
  clean_ids <- sub("\\.[0-9]+$", "", gene_ids)
  mapped <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = clean_ids,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  valid_idx <- !is.na(mapped) & nzchar(mapped)
  counts_sub <- counts_mat[valid_idx, , drop = FALSE]
  symbols <- unname(mapped[valid_idx])

  # 标准化人类线粒体蛋白基因符号（org.Hs.eg.db 常返回 ND1/COX1，统一转为 HGNC 标准 MT-* 前缀）
  mt_map <- c(
    ND1 = "MT-ND1", ND2 = "MT-ND2", COX1 = "MT-CO1", COX2 = "MT-CO2",
    ATP8 = "MT-ATP8", ATP6 = "MT-ATP6", COX3 = "MT-CO3", ND3 = "MT-ND3",
    ND4L = "MT-ND4L", ND4 = "MT-ND4", ND5 = "MT-ND5", ND6 = "MT-ND6",
    CYTB = "MT-CYB"
  )
  mt_hit <- symbols %in% names(mt_map)
  if (any(mt_hit)) {
    symbols[mt_hit] <- unname(mt_map[symbols[mt_hit]])
  }

  # 通过稀疏指示矩阵对重复 Gene Symbol 求和，保持稀疏矩阵格式
  uniq_syms <- unique(symbols)
  row_idx <- match(symbols, uniq_syms)
  agg_mat <- Matrix::sparseMatrix(
    i = row_idx,
    j = seq_along(symbols),
    x = 1,
    dims = c(length(uniq_syms), nrow(counts_sub)),
    dimnames = list(uniq_syms, NULL)
  )
  out_mat <- agg_mat %*% counts_sub
  return(as(out_mat, "dgCMatrix"))
}

# 从 GEO Series Matrix 提取样本临床分组（DKD vs Control），失败时回退文件名匹配
get_geo_condition_map <- function(gse_id) {
  tryCatch({
    gse_list <- getGEO(gse_id, GSEMatrix = TRUE, getGPL = FALSE)
    pdata <- pData(gse_list[[1]])
    text_cols <- grep("title|source_name|characteristics", colnames(pdata), ignore.case = TRUE, value = TRUE)
    combined_txt <- apply(pdata[, text_cols, drop = FALSE], 1, paste, collapse = " | ")
    cond <- ifelse(
      grepl("control|healthy|normal|non-diabetic|ctrl", combined_txt, ignore.case = TRUE),
      "Control",
      ifelse(grepl("diabet|dkd|dn|nephropathy", combined_txt, ignore.case = TRUE), "DKD", NA_character_)
    )
    setNames(cond, rownames(pdata))
  }, error = function(e) {
    message("    警告: 无法获取 ", gse_id, " GEO 表型信息，将回退到文件名匹配分组。")
    character(0)
  })
}

infer_sample_condition <- function(sample_name, cond_map) {
  gsm <- regmatches(sample_name, regexpr("GSM[0-9]+", sample_name))
  if (length(gsm) == 1 && gsm %in% names(cond_map) && !is.na(cond_map[[gsm]])) {
    return(cond_map[[gsm]])
  }
  ifelse(grepl("ctrl|control|healthy|normal|non[-_]?diabet", sample_name, ignore.case = TRUE), "Control", "DKD")
}

cond_map_131882 <- if ("GSE131882" %in% selected_cohorts) get_geo_condition_map("GSE131882") else character(0)
cond_map_195460 <- if ("GSE195460" %in% selected_cohorts) get_geo_condition_map("GSE195460") else character(0)

seurat_list <- list()

# 2A. 读取 GSE131882 样本
rds_files <- files_131882[grepl("dgecounts\\.rds(\\.gz)?$", files_131882, ignore.case = TRUE)]
message(">>> 检测到 GSE131882 RDS 样本数: ", length(rds_files))

for (f in rds_files) {
  sample_name <- gsub("\\.dgecounts\\.rds(\\.gz)?$", "", basename(f))
  message("    加载 GSE131882 样本: ", sample_name)
  counts <- convert_ensembl_to_symbol(extract_zumis_counts(f))
  seu <- CreateSeuratObject(counts = counts, project = sample_name, min.cells = 3, min.features = 200)
  seu$dataset <- "GSE131882"
  seu$sample_id <- sample_name
  seu$condition <- infer_sample_condition(sample_name, cond_map_131882)
  seurat_list[[sample_name]] <- seu
}

# 2B. 读取 GSE195460 的 snRNA-seq .h5 文件（排除 peak_bc ATAC 文件）
h5_rna_files <- files_195460[grepl("filtered_feature_bc_matrix\\.h5$", files_195460, ignore.case = TRUE)]
message(">>> 检测到 GSE195460 RNA H5 样本数: ", length(h5_rna_files))

for (f in h5_rna_files) {
  sample_name <- gsub("_filtered_feature_bc_matrix\\.h5$", "", basename(f))
  message("    加载 GSE195460 样本: ", sample_name)
  mat <- Read10X_h5(f)
  # 若为多模态列表，仅取 Gene Expression
  if (is.list(mat) && "Gene Expression" %in% names(mat)) {
    mat <- mat[["Gene Expression"]]
  }
  mat <- convert_ensembl_to_symbol(mat)
  seu <- CreateSeuratObject(counts = mat, project = sample_name, min.cells = 3, min.features = 200)
  seu$dataset <- "GSE195460"
  seu$sample_id <- sample_name
  seu$condition <- infer_sample_condition(sample_name, cond_map_195460)
  seurat_list[[sample_name]] <- seu
}

if (length(seurat_list) == 0) {
  stop("未加载到任何样本，请检查 GEO 下载目录中的实际文件名。")
}

# ------------------------------------------------------------------------------
# Step 3: 统一单核转录组 (snRNA-seq) 质控标准
# 注：snRNA-seq 的线粒体比例通常低于 scRNA-seq，常用阈值 percent.mt < 5% 或 < 10%
# ------------------------------------------------------------------------------
seu_merged <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(seurat_list))
seu_merged <- JoinLayers(seu_merged)
seu_merged[["percent.mt"]] <- PercentageFeatureSet(seu_merged, pattern = "^MT-")

# 保存质控前分布图
p_qc_before <- VlnPlot(
  seu_merged,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  group.by = "dataset",
  pt.size = 0
)
ggsave("results/qc/01_qc_before_filter.pdf", p_qc_before, width = 12, height = 5)

# 执行严格质控过滤（建议根据具体样本小提琴图微调上限）
seu_filtered <- subset(
  seu_merged,
  subset = nFeature_RNA >= 400 & nFeature_RNA <= 6000 &
           nCount_RNA >= 500 & nCount_RNA <= 25000 &
           percent.mt < 5
)

message(">>> 质控前细胞数: ", ncol(seu_merged), " | 质控后细胞数: ", ncol(seu_filtered))
message(">>> 样本分组交叉表（请务必核对是否与 GEO 元数据一致）:")
print(table(seu_filtered$sample_id, seu_filtered$condition))

# ------------------------------------------------------------------------------
# Step 4: 标准化、PCA 与 Harmony 跨样本/跨队列整合
# ------------------------------------------------------------------------------
seu_filtered <- NormalizeData(seu_filtered)
seu_filtered <- FindVariableFeatures(seu_filtered, selection.method = "vst", nfeatures = 3000)
seu_filtered <- ScaleData(seu_filtered, vars.to.regress = c("percent.mt", "nCount_RNA"))
seu_filtered <- RunPCA(seu_filtered, npcs = 40, verbose = FALSE)

if (length(unique(seu_filtered$dataset)) > 1) {
  harmony_vars <- c("dataset", "sample_id")
} else {
  harmony_vars <- "sample_id"
}

seu_filtered <- RunHarmony(
  object = seu_filtered,
  group.by.vars = harmony_vars,
  reduction.use = "pca",
  dims.use = 1:30
)

seu_filtered <- RunUMAP(seu_filtered, reduction = "harmony", dims = 1:30)
seu_filtered <- FindNeighbors(seu_filtered, reduction = "harmony", dims = 1:30)
seu_filtered <- FindClusters(seu_filtered, resolution = 0.6)

# ------------------------------------------------------------------------------
# Step 5: 肾脏核心细胞类型经典 Marker 气泡图（辅助人工精准注释）
# ------------------------------------------------------------------------------
kidney_markers <- list(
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

p_dot <- DotPlot(seu_filtered, features = unique(unlist(kidney_markers))) +
  RotatedAxis() +
  ggtitle("DKD Kidney Cluster Markers")
ggsave("results/qc/02_cluster_markers_dotplot.pdf", p_dot, width = 16, height = 8)

saveRDS(seu_filtered, "data/processed/dkd_integrated_seurat.rds")
message(">>> 完成！已保存整合后 Seurat 对象至 data/processed/dkd_integrated_seurat.rds")
message(">>> 下一步：请先查看 02_cluster_markers_dotplot.pdf 确认各 cluster 注释，并在 02 脚本中映射 cell_type。")
