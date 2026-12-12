# ==============================================================================
# 04_spatial_colocalization.R
# 作用 (Figure 4)：
#   1) 批量读取 KPMP 53 例人类 DKD 10x Visium 空间转录组切片
#   2) 预先构建单细胞参考图谱 (dkd_scored_seurat.rds 分层抽样 + SCTransform/PCA 仅运行 1 次)
#   3) 对每例切片执行细胞类型比例反卷积 (FindTransferAnchors / RCTD)、SenMayo 衰老评分、
#      脂质重编程评分、纤维化评分及关键基因空间表达提取
#   4) 计算 Spot 级 Spearman 空间共定位相关性 & PT_Injured 高富集区 1-ring 6-近邻微环境富集
#   5) 跨全部有效切片汇总 Meta 统计检验并输出高分辨率出版级图表
# 运行：Rscript 04_spatial_colocalization.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Matrix)
})

dir.create("data/spatial/KPMP_Visium", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/spatial", recursive = TRUE, showWarnings = FALSE)

options(future.globals.maxSize = 4 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) {
  future::plan("sequential")
}

# ------------------------------------------------------------------------------
# Step 1: 扫描 KPMP Visium 目录并预构建一次单细胞参考对象
# ------------------------------------------------------------------------------
spatial_root <- "data/spatial/KPMP_Visium"
sample_dirs <- sort(list.dirs(spatial_root, full.names = TRUE, recursive = FALSE))

if (length(sample_dirs) == 0) {
  stop("未在 ", spatial_root, " 下检测到 Visium 样本目录。")
}
message(">>> 检测到 KPMP Visium 切片目录数: ", length(sample_dirs))

ref_cache <- "data/processed/spatial_sc_ref_sct.rds"
if (file.exists(ref_cache)) {
  message(">>> 读取已缓存的单细胞空间反卷积参考图谱: ", ref_cache)
  ref_sub <- readRDS(ref_cache)
} else {
  sc_ref <- readRDS("data/processed/dkd_scored_seurat.rds")
  DefaultAssay(sc_ref) <- "RNA"
  if (!"cell_type" %in% colnames(sc_ref@meta.data)) {
    stop("单细胞参考对象缺少 cell_type 列，请先完成细胞注释。")
  }

  # 分层抽样（每类最多 1500 细胞，总计约 10,000-12,000 细胞，100% 保留稀有群）
  set.seed(12345)
  cells_by_ct <- split(colnames(sc_ref), sc_ref$cell_type)
  keep_cells <- unlist(lapply(cells_by_ct, function(cs) {
    if (length(cs) <= 1500) cs else sample(cs, 1500)
  }), use.names = FALSE)
  if (length(keep_cells) > 12000) {
    keep_cells <- unlist(lapply(cells_by_ct, function(cs) {
      cap <- ifelse(length(cs) <= 800, length(cs), 900)
      if (length(cs) <= cap) cs else sample(cs, cap)
    }), use.names = FALSE)
  }

  message(">>> 预计算单细胞空间反卷积参考图谱（分层抽样细胞数 = ", length(keep_cells), "）...")
  ref_sub <- subset(sc_ref, cells = keep_cells)
  ref_sub <- DietSeurat(ref_sub, assays = "RNA", layers = c("counts", "data"))
  if (inherits(ref_sub[["RNA"]], "Assay5")) {
    ref_sub <- JoinLayers(ref_sub)
  }
  ref_sub <- SCTransform(ref_sub, verbose = FALSE) %>% RunPCA(npcs = 30, verbose = FALSE)
  saveRDS(ref_sub, ref_cache)
  rm(sc_ref); gc()
  message(">>> 单细胞参考 SCTransform + PCA 预计算完成并已缓存！")
}

# 加载基因集
gmt_path <- "data/genesets/SAUL_SEN_MAYO.gmt"
if (!file.exists(gmt_path)) {
  stop("缺少衰老基因集文件: ", gmt_path)
}
senmayo_genes <- unique(strsplit(readLines(gmt_path, warn = FALSE)[1], "\t")[[1]][-c(1, 2)])
lipid_genes   <- c("LPCAT3", "ACSL4", "ALOX5", "PPARG", "CD36", "PTGS2", "CPT1A", "FABP4")
fibrosis_genes <- c("COL1A1", "COL1A2", "COL3A1", "ACTA2", "FN1", "TGFB1", "POSTN", "TIMP1")
key_genes_extract <- c("LPCAT3", "FN1", "ALOX5", "ACSL4", "SLCO2A1", "CDKN1A", "VCAM1", "HAVCR1")

# ------------------------------------------------------------------------------
# Step 2: 核心工具函数（Seurat v5 兼容坐标提取、模块评分、1-ring 邻域富集）
# ------------------------------------------------------------------------------
safe_add_score <- function(obj, genes, score_name) {
  use_g <- intersect(genes, rownames(obj))
  if (length(use_g) < 3) {
    obj[[score_name]] <- NA_real_
    return(obj)
  }
  res_obj <- tryCatch({
    tmp <- AddModuleScore(obj, features = list(use_g), name = score_name, ctrl = min(100, max(10, floor(nrow(obj) / 20))))
    tmp[[score_name]] <- tmp[[paste0(score_name, "1")]]
    tmp[[paste0(score_name, "1")]] <- NULL
    tmp
  }, error = function(e) {
    mat <- GetAssayData(obj, assay = DefaultAssay(obj), layer = "data")
    obj[[score_name]] <- as.numeric(Matrix::colMeans(mat[use_g, , drop = FALSE]))
    obj
  })
  return(res_obj)
}

get_xy_coords <- function(sp_obj) {
  tc <- GetTissueCoordinates(sp_obj)
  num_cols <- which(sapply(tc, is.numeric))
  if (length(num_cols) < 2) {
    stop("GetTissueCoordinates 未返回至少 2 列数值坐标")
  }
  xy <- as.matrix(tc[, num_cols[1:2], drop = FALSE])
  if (!is.null(rownames(tc)) && all(colnames(sp_obj) %in% rownames(tc))) {
    xy <- xy[colnames(sp_obj), , drop = FALSE]
  } else if ("cell" %in% colnames(tc) && all(colnames(sp_obj) %in% tc$cell)) {
    rownames(xy) <- tc$cell
    xy <- xy[colnames(sp_obj), , drop = FALSE]
  } else {
    rownames(xy) <- colnames(sp_obj)
  }
  colnames(xy) <- c("x", "y")
  return(xy)
}

compute_neighborhood_enrichment <- function(sp_obj, target_col = "PT_Injured", score_cols) {
  meta <- sp_obj@meta.data
  if (!target_col %in% colnames(meta)) return(NULL)
  xy <- get_xy_coords(sp_obj)
  dist_mat <- as.matrix(dist(xy))
  diag(dist_mat) <- Inf

  # 取每个 Spot 最近的 6 个邻居（Visium 六边形一阶邻域）
  k_nn <- min(6L, nrow(xy) - 1L)
  nn_idx <- apply(dist_mat, 1, function(d) order(d)[1:k_nn])

  t_vals <- meta[[target_col]]
  q75 <- quantile(t_vals, probs = 0.75, na.rm = TRUE)
  high_spots <- which(t_vals >= q75 & t_vals > 0)
  if (length(high_spots) < 5) {
    # 若 0 值较多，退化为取 Top 25% 非零或严格前 25% 排序 Spot
    high_spots <- order(t_vals, decreasing = TRUE)[1:max(5L, floor(nrow(meta) * 0.25))]
  }
  neighbor_spots <- unique(as.integer(nn_idx[, high_spots]))
  neighbor_only <- setdiff(neighbor_spots, high_spots)
  background_spots <- setdiff(seq_len(nrow(meta)), union(high_spots, neighbor_only))
  if (length(neighbor_only) < 5 || length(background_spots) < 5) return(NULL)

  out_list <- lapply(score_cols, function(sc) {
    if (!sc %in% colnames(meta)) return(NULL)
    val_high  <- meta[[sc]][high_spots]
    val_niche <- meta[[sc]][neighbor_only]
    val_bg    <- meta[[sc]][background_spots]
    wt_niche <- tryCatch(wilcox.test(val_niche, val_bg)$p.value, error = function(e) NA_real_)
    wt_high  <- tryCatch(wilcox.test(val_high, val_bg)$p.value, error = function(e) NA_real_)
    data.frame(
      score = sc,
      n_high = length(high_spots),
      n_niche = length(neighbor_only),
      n_bg = length(background_spots),
      mean_target_high = mean(val_high, na.rm = TRUE),
      mean_niche_ring = mean(val_niche, na.rm = TRUE),
      mean_background = mean(val_bg, na.rm = TRUE),
      wilcox_niche_vs_bg_p = wt_niche,
      wilcox_high_vs_bg_p = wt_high,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(out_list)
}

# ------------------------------------------------------------------------------
# Step 3: 逐切片运行空间反卷积、打分、相关性与邻域微环境检验
# ------------------------------------------------------------------------------
all_cor_list <- list()
all_niche_list <- list()
slice_qc_list <- list()
spot_counts_map <- numeric()

for (sdir in sample_dirs) {
  sname <- basename(sdir)
  h5_file <- list.files(sdir, pattern = "filtered_feature_bc_matrix\\.h5$", full.names = TRUE)[1]
  if (is.na(h5_file)) {
    message("    跳过（无 .h5）: ", sname)
    next
  }

  res_status <- tryCatch({
    sp <- Load10X_Spatial(data.dir = sdir, filename = basename(h5_file))
    n_raw <- ncol(sp)
    sp <- subset(sp, subset = nCount_Spatial >= 200 & nFeature_Spatial >= 100)
    n_filt <- ncol(sp)
    if (n_filt < 80) {
      message(sprintf("    跳过 %s（过滤后 Spot 过少: %d/%d）", sname, n_filt, n_raw))
      return(list(ok = FALSE, n_filt = n_filt))
    }

    sp <- SCTransform(sp, assay = "Spatial", verbose = FALSE)
    npcs_use <- min(30L, ncol(sp) - 2L)
    sp <- RunPCA(sp, npcs = npcs_use, verbose = FALSE)
    dims_use <- 1:min(25L, ncol(sp[["pca"]]))

    anchors <- FindTransferAnchors(
      reference = ref_sub,
      query = sp,
      normalization.method = "SCT",
      reference.reduction = "pca",
      dims = dims_use,
      verbose = FALSE
    )
    pred <- TransferData(
      anchorset = anchors,
      refdata = ref_sub$cell_type,
      weight.reduction = sp[["pca"]],
      dims = dims_use,
      verbose = FALSE
    )
    prob_cols <- setdiff(grep("^prediction\\.score\\.", colnames(pred), value = TRUE), "prediction.score.max")
    for (pc in prob_cols) {
      ct_name <- gsub("^prediction\\.score\\.", "", pc)
      sp[[ct_name]] <- as.numeric(pred[colnames(sp), pc])
    }

    # 通路模块评分
    DefaultAssay(sp) <- "SCT"
    sp <- safe_add_score(sp, senmayo_genes, "SenMayo_Score")
    sp <- safe_add_score(sp, lipid_genes, "Lipid_Reprog_Score")
    sp <- safe_add_score(sp, fibrosis_genes, "Fibrosis_Score")

    # 提取关键基因 SCT 标准化表达到 meta.data
    sct_mat <- GetAssayData(sp, assay = "SCT", layer = "data")
    for (kg in intersect(key_genes_extract, rownames(sct_mat))) {
      sp[[kg]] <- as.numeric(sct_mat[kg, colnames(sp)])
    }

    # Spot 级 Spearman 相关性检验
    test_vars <- intersect(
      c("PT_Injured", "PT_Healthy", "Fibroblast", "Podocyte", "Endothelial", "Immune_B", "Immune_T",
        "Lipid_Reprog_Score", "SenMayo_Score", "Fibrosis_Score", key_genes_extract),
      colnames(sp@meta.data)
    )
    cor_df <- NULL
    if (length(test_vars) >= 4) {
      cor_mat <- suppressWarnings(cor(sp@meta.data[, test_vars, drop = FALSE], method = "spearman", use = "pairwise.complete.obs"))
      cor_df <- as.data.frame(as.table(cor_mat), stringsAsFactors = FALSE)
      colnames(cor_df) <- c("var1", "var2", "rho")
      cor_df$sample <- sname
      cor_df$n_spots <- n_filt
    }

    # 1-ring 邻域微环境富集
    niche_cols <- intersect(c("SenMayo_Score", "Fibrosis_Score", "Lipid_Reprog_Score", "Fibroblast", "LPCAT3", "FN1", "ALOX5"), colnames(sp@meta.data))
    niche_res <- compute_neighborhood_enrichment(sp, target_col = "PT_Injured", score_cols = niche_cols)
    if (!is.null(niche_res)) {
      niche_res$sample <- sname
      niche_res$n_spots <- n_filt
    }

    qc_row <- data.frame(
      sample = sname, n_raw_spots = n_raw, n_filtered_spots = n_filt,
      mean_PT_Injured = mean(sp$PT_Injured, na.rm = TRUE),
      mean_SenMayo = mean(sp$SenMayo_Score, na.rm = TRUE),
      mean_Fibrosis = mean(sp$Fibrosis_Score, na.rm = TRUE),
      stringsAsFactors = FALSE
    )

    list(ok = TRUE, n_filt = n_filt, cor_df = cor_df, niche_res = niche_res, qc_row = qc_row, sp = sp)
  }, error = function(e) {
    message(sprintf("    [警告] 切片 %s 处理失败: %s", sname, e$message))
    list(ok = FALSE, n_filt = 0)
  })

  if (isTRUE(res_status$ok)) {
    spot_counts_map[sname] <- res_status$n_filt
    slice_qc_list[[sname]] <- res_status$qc_row
    if (!is.null(res_status$cor_df)) all_cor_list[[sname]] <- res_status$cor_df
    if (!is.null(res_status$niche_res)) all_niche_list[[sname]] <- res_status$niche_res
    message(sprintf(">>> [%d/%d] %s 完成 (%d spots)", length(slice_qc_list), length(sample_dirs), sname, res_status$n_filt))
    # 暂存空间图：仅对前 6 个 spots >= 900 的大切片即时出图，避免全存内存
    if (res_status$n_filt >= 900 && length(list.files("results/spatial", pattern = "_spatial_colocalization\\.pdf$")) < 6) {
      plot_feats <- intersect(c("PT_Injured", "Fibroblast", "Lipid_Reprog_Score", "SenMayo_Score", "Fibrosis_Score", "LPCAT3"), colnames(res_status$sp@meta.data))
      tryCatch({
        p_sp <- SpatialFeaturePlot(res_status$sp, features = plot_feats, ncol = 3)
        ggsave(sprintf("results/spatial/%s_spatial_colocalization.pdf", sname), p_sp, width = 14, height = 9)
      }, error = function(e) message("    绘图跳过: ", e$message))
    }
    if (res_status$n_filt >= 1000 && length(list.files("data/processed", pattern = "^spatial_.*\\.rds$")) < 3) {
      saveRDS(res_status$sp, sprintf("data/processed/spatial_%s_scored.rds", sname))
    }
  }
  rm(res_status); gc()
}

# ------------------------------------------------------------------------------
# Step 4: 跨切片 Meta 统计检验与汇总图输出
# ------------------------------------------------------------------------------
qc_df <- bind_rows(slice_qc_list)
write.csv(qc_df, "results/spatial/kpmp_visium_slice_qc_summary.csv", row.names = FALSE)
message(">>> 成功处理 KPMP Visium 切片数: ", nrow(qc_df), " / ", length(sample_dirs))

niche_all <- bind_rows(all_niche_list)
write.csv(niche_all, "results/spatial/all_samples_niche_enrichment.csv", row.names = FALSE)

cor_all <- bind_rows(all_cor_list)
write.csv(cor_all, "results/spatial/all_samples_spot_correlations.csv", row.names = FALSE)

# 4A. 跨切片配对 Wilcoxon 检验：PT_Injured 1-ring 邻域与核心区 vs 背景区
if (nrow(niche_all) > 0) {
  meta_niche <- niche_all %>%
    group_by(score) %>%
    summarise(
      n_biopsies = n(),
      median_bg = median(mean_background, na.rm = TRUE),
      median_niche_ring = median(mean_niche_ring, na.rm = TRUE),
      median_target_high = median(mean_target_high, na.rm = TRUE),
      pct_niche_gt_bg = mean(mean_niche_ring > mean_background, na.rm = TRUE) * 100,
      pct_high_gt_bg = mean(mean_target_high > mean_background, na.rm = TRUE) * 100,
      paired_p_niche_vs_bg = tryCatch(wilcox.test(mean_niche_ring, mean_background, paired = TRUE)$p.value, error = function(e) NA_real_),
      paired_p_high_vs_bg = tryCatch(wilcox.test(mean_target_high, mean_background, paired = TRUE)$p.value, error = function(e) NA_real_),
      .groups = "drop"
    ) %>%
    mutate(
      fdr_niche_vs_bg = p.adjust(paired_p_niche_vs_bg, method = "BH"),
      fdr_high_vs_bg = p.adjust(paired_p_high_vs_bg, method = "BH")
    ) %>%
    arrange(paired_p_niche_vs_bg)

  write.csv(meta_niche, "results/spatial/meta_niche_enrichment_53_biopsies.csv", row.names = FALSE)
  message(">>> 跨切片 1-Ring 微环境邻域富集 Meta 统计:")
  print(as.data.frame(meta_niche))

  # 绘制 01_meta_niche_enrichment_boxplots.pdf
  niche_long <- niche_all %>%
    select(sample, score, mean_background, mean_niche_ring, mean_target_high) %>%
    pivot_longer(cols = c("mean_background", "mean_niche_ring", "mean_target_high"),
                 names_to = "region", values_to = "value") %>%
    mutate(
      region = factor(region,
                      levels = c("mean_background", "mean_niche_ring", "mean_target_high"),
                      labels = c("Background", "PT_Injured 1-Ring Niche", "PT_Injured High"))
    )

  p_niche <- ggplot(niche_long, aes(x = region, y = value, fill = region)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.85) +
    geom_jitter(width = 0.15, size = 0.9, alpha = 0.45) +
    facet_wrap(~score, scales = "free_y", ncol = 4) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 22, hjust = 1), legend.position = "none") +
    labs(title = sprintf("KPMP Spatial Niche Enrichment Around PT_Injured Spots (n=%d biopsies)", length(unique(niche_all$sample))),
         x = "", y = "Mean Spot Score / Expression")
  ggsave("results/spatial/01_meta_niche_enrichment_boxplots.pdf", p_niche, width = 14, height = 8)
}

# 4B. 跨切片 Spot 级 Spearman 相关系数 Meta 汇总
if (nrow(cor_all) > 0) {
  meta_cor <- cor_all %>%
    filter(var1 != var2, is.finite(rho)) %>%
    group_by(var1, var2) %>%
    summarise(
      n_biopsies = n(),
      median_rho = median(rho, na.rm = TRUE),
      mean_rho = mean(rho, na.rm = TRUE),
      pct_positive = mean(rho > 0, na.rm = TRUE) * 100,
      wilcox_p = tryCatch(wilcox.test(rho, mu = 0)$p.value, error = function(e) NA_real_),
      .groups = "drop"
    ) %>%
    mutate(fdr = p.adjust(wilcox_p, method = "BH")) %>%
    arrange(fdr, desc(abs(median_rho)))

  write.csv(meta_cor, "results/spatial/meta_spot_correlations_53_biopsies.csv", row.names = FALSE)
  message(">>> 跨切片核心共定位相关 (PT_Injured / Lipid_Reprog_Score / SenMayo_Score / Fibrosis_Score):")
  print(as.data.frame(
    meta_cor %>%
      filter(var1 %in% c("PT_Injured", "Lipid_Reprog_Score", "SenMayo_Score"),
             var2 %in% c("PT_Injured", "Fibroblast", "Podocyte", "Lipid_Reprog_Score", "SenMayo_Score", "Fibrosis_Score", "LPCAT3", "FN1", "ALOX5", "ACSL4", "CDKN1A")) %>%
      arrange(var1, desc(abs(median_rho)))
  ))

  hm_vars_row <- intersect(c("PT_Injured", "PT_Healthy", "Fibroblast", "Podocyte", "Lipid_Reprog_Score", "SenMayo_Score", "Fibrosis_Score"), unique(meta_cor$var1))
  hm_vars_col <- intersect(c("PT_Injured", "Fibroblast", "Lipid_Reprog_Score", "SenMayo_Score", "Fibrosis_Score", "LPCAT3", "FN1", "ALOX5", "ACSL4", "SLCO2A1", "CDKN1A", "VCAM1"), unique(meta_cor$var2))

  hm_sub <- meta_cor %>%
    filter(var1 %in% hm_vars_row, var2 %in% hm_vars_col) %>%
    mutate(
      sig = case_when(fdr < 0.001 ~ "***", fdr < 0.01 ~ "**", fdr < 0.05 ~ "*", TRUE ~ ""),
      var1 = factor(var1, levels = rev(hm_vars_row)),
      var2 = factor(var2, levels = hm_vars_col)
    )

  p_hm <- ggplot(hm_sub, aes(x = var2, y = var1, fill = median_rho)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f%s", median_rho, sig)), size = 3) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-0.7, 0.7), oob = scales::squish) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 28, hjust = 1)) +
    labs(title = sprintf("KPMP Spatial Spot-Level Colocalization (Median Spearman rho across n=%d biopsies)", nrow(qc_df)),
         x = "", y = "")
  ggsave("results/spatial/02_meta_spot_correlation_summary.pdf", p_hm, width = 12, height = 6)
}

message(">>> Figure 4 KPMP 空间共定位分析全部完成！")
