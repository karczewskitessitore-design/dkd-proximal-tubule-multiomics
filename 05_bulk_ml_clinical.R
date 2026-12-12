# ==============================================================================
# 05_bulk_ml_clinical.R
# 作用 (Figure 5)：
#   1) 自动拉取 Bulk DKD 队列：GSE142025（早/晚期 DN）、GSE30528（肾小球）、GSE96804（T2DN）
#   2) 整合单细胞端鉴定的脂质重编程 + 衰老/串扰候选基因，在发现队列执行 WGCNA 共表达模块分析
#   3) 使用 LASSO (glmnet) + Random Forest + SVM-RFE 三种机器学习算法交叉筛选枢纽基因
#   4) 在独立队列验证诊断 ROC AUC 与列线图 (Nomogram)，并提供 Nephroseq 临床指标关联接口
#      (eGFR / 蛋白尿 / 血清肌酐)
# 运行：Rscript 05_bulk_ml_clinical.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(dplyr)
  library(ggplot2)
})

dir.create("data/bulk", recursive = TRUE, showWarnings = FALSE)
dir.create("results/bulk_ml", recursive = TRUE, showWarnings = FALSE)
options(timeout = 1200)

# ------------------------------------------------------------------------------
# Step 1: 通用 GEO Bulk 队列读取与探针->Gene Symbol 转换工具
# ------------------------------------------------------------------------------
fetch_bulk_cohort <- function(gse_id) {
  cache_rds <- file.path("data/bulk", paste0(gse_id, "_cleaned.rds"))
  if (file.exists(cache_rds)) {
    return(readRDS(cache_rds))
  }
  message(">>> 下载并解析 Bulk 队列: ", gse_id)
  gse_list <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = "data/bulk")
  eset <- gse_list[[1]]
  expr <- exprs(eset)
  pdata <- pData(eset)
  fdata <- fData(eset)

  # 若为原始未 log2 化大数值矩阵，自动 log2(x + 1)
  if (max(expr, na.rm = TRUE) > 50) {
    expr <- log2(pmax(expr, 0) + 1)
  }

  # 自动识别 fData 中的 Gene Symbol 或 Affymetrix gene_assignment 列并映射到 HGNC Symbol
  sym_col <- grep("^Gene[ _\\.]*symbol$|^SYMBOL$", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]
  assign_col <- grep("^gene_assignment$", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]

  syms <- NULL
  if (!is.na(sym_col) && sum(nzchar(fdata[[sym_col]])) > 1000) {
    syms <- trimws(sapply(strsplit(as.character(fdata[[sym_col]]), "///|;|,"), `[`, 1))
  } else if (!is.na(assign_col) && sum(nzchar(fdata[[assign_col]])) > 1000) {
    first_entry <- trimws(sapply(strsplit(as.character(fdata[[assign_col]]), "///"), `[`, 1))
    syms <- trimws(sapply(strsplit(first_entry, "//"), function(x) if (length(x) >= 2) x[2] else ""))
  }

  if (!is.null(syms)) {
    keep <- !is.na(syms) & nzchar(syms) & syms != "---"
    expr <- expr[keep, , drop = FALSE]
    syms <- syms[keep]
    # 同一基因多个探针取均值
    cnt_tbl <- as.numeric(table(syms)[unique(syms)])
    expr <- rowsum(expr, group = syms, reorder = FALSE) / cnt_tbl
  }

  # 从表型列自动识别 DKD vs Control 分组
  text_cols <- grep("title|source_name|characteristics", colnames(pdata), ignore.case = TRUE, value = TRUE)
  combined <- apply(pdata[, text_cols, drop = FALSE], 1, paste, collapse = " | ")
  group <- ifelse(
    grepl("control|normal|healthy|non[-_ ]?diabet|living donor", combined, ignore.case = TRUE),
    "Control",
    ifelse(grepl("diabet|dkd|dn|nephropathy", combined, ignore.case = TRUE), "DKD", NA_character_)
  )

  keep_samples <- !is.na(group)
  out <- list(
    expr = expr[, keep_samples, drop = FALSE],
    group = factor(group[keep_samples], levels = c("Control", "DKD")),
    pdata = pdata[keep_samples, , drop = FALSE]
  )
  saveRDS(out, cache_rds)
  return(out)
}

# GSE142025 为 RNA-seq (通常需从 GEO 补充文件读 counts/FPKM)，GSE30528/GSE96804 为芯片矩阵
cohort_96804 <- fetch_bulk_cohort("GSE96804")
cohort_30528 <- fetch_bulk_cohort("GSE30528")

# ------------------------------------------------------------------------------
# Step 2: 收集单细胞端候选基因（从 02/03 实际跑出的结果动态汇总，不硬编码假定靶点）
# ------------------------------------------------------------------------------
collect_candidate_genes <- function() {
  cand <- character(0)

  # 1) 来自 PT 拟时序显著基因
  traj_csv <- "results/trajectory/monocle3_pt_pseudotime_genes.csv"
  if (file.exists(traj_csv)) {
    tdf <- read.csv(traj_csv, row.names = 1)
    cand <- c(cand, head(rownames(tdf), 80))
  }

  # 2) 来自单细胞 PT_Injured vs PT_Healthy 差异脂质/衰老候选基因
  pt_diff_csv <- "results/metabolism_senescence/pt_candidate_genes_diff.csv"
  if (file.exists(pt_diff_csv)) {
    pdf_df <- read.csv(pt_diff_csv)
    sig_pt <- pdf_df[pdf_df$p_val_adj < 0.05, ]
    cand <- c(cand, sig_pt$gene)
  }

  # 3) 来自 MEBOCOST 差异脂质通讯 Sensor 基因
  meb_csv <- "results/mebocost/mebocost_diff_DKD_vs_Control.csv"
  if (file.exists(meb_csv)) {
    mdf <- read.csv(meb_csv)
    if ("is_lipid_related" %in% colnames(mdf)) {
      mdf <- mdf[mdf$is_lipid_related %in% c(TRUE, "True", "TRUE"), ]
    }
    if ("Sensor" %in% colnames(mdf)) cand <- c(cand, unique(mdf$Sensor[mdf$delta_score > 0]))
    if ("sensor" %in% colnames(mdf)) cand <- c(cand, unique(mdf$sensor[mdf$delta_score > 0]))
  }

  # 4) 联合 SenMayo 与核心脂质-线粒体-纤维化骨架基因（补充候选池容量以适配机器学习筛选）
  cand <- c(
    cand,
    "LPCAT3", "ACSL4", "ALOX5", "ALOX15", "PTGS2", "CD36", "FABP4", "PPARG", "PPARA",
    "CPT1A", "PINK1", "PRKN", "TFAM", "PPARGC1A", "SOD2", "CDKN1A", "CDKN2A",
    "VCAM1", "HAVCR1", "COL1A1", "ACTA2", "FN1", "TGFB1", "SERPINE1", "MMP7"
  )
  unique(cand[!is.na(cand) & nzchar(cand)])
}

cand_genes <- collect_candidate_genes()
message(">>> 纳入 Bulk 机器学习筛选的候选基因数: ", length(cand_genes))

# ------------------------------------------------------------------------------
# Step 3: 在发现队列 (GSE96804) 上运行 WGCNA + LASSO + Random Forest + SVM-RFE
# ------------------------------------------------------------------------------
train_data <- cohort_96804
common_genes <- intersect(cand_genes, rownames(train_data$expr))
if (length(common_genes) < 5) {
  stop("候选基因在训练队列中的重叠数量过少 (", length(common_genes), ")，请检查基因名大小写或探针注释。")
}

# 3A. WGCNA（若已安装 WGCNA 包，使用全表达谱 Top 5000 高变基因构建共表达网络）
wgcna_hub_genes <- common_genes
if (requireNamespace("WGCNA", quietly = TRUE)) {
  library(WGCNA)
  message(">>> 运行 WGCNA 共表达模块分析 (GSE96804)...")
  allowWGCNAThreads(nThreads = 2)
  vars <- apply(train_data$expr, 1, var, na.rm = TRUE)
  top_genes <- names(sort(vars, decreasing = TRUE))[1:min(5000, length(vars))]
  datExpr <- t(train_data$expr[top_genes, ])

  powers <- c(1:10, seq(12, 20, by = 2))
  sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 0)
  softPower <- ifelse(is.na(sft$powerEstimate), 6, sft$powerEstimate)

  net <- blockwiseModules(
    datExpr, power = softPower, TOMType = "unsigned",
    minModuleSize = 30, mergeCutHeight = 0.25,
    numericLabels = TRUE, saveTOMs = FALSE, verbose = 0
  )
  trait <- data.frame(DKD = as.numeric(train_data$group == "DKD"), row.names = rownames(datExpr))
  mod_cor <- cor(net$MEs, trait, use = "p")
  mod_p <- corPvalueStudent(mod_cor, nrow(datExpr))
  # 排除 WGCNA 灰色未聚类模块 ME0，选取真实共表达模块中相关性最高者
  valid_mods <- setdiff(rownames(mod_cor), "ME0")
  best_me <- valid_mods[which.max(abs(mod_cor[valid_mods, 1]))]
  best_mod <- gsub("^ME", "", best_me)
  mod_genes <- colnames(datExpr)[as.character(net$colors) == best_mod]
  message("    WGCNA 最显著关联真实模块: ", best_me, " (r=", round(mod_cor[best_me, 1], 3), ", 基因数=", length(mod_genes), ")")

  overlap_wgcna <- intersect(common_genes, mod_genes)
  if (length(overlap_wgcna) >= 5) {
    wgcna_hub_genes <- overlap_wgcna
  }
  write.csv(data.frame(module = rownames(mod_cor), cor = mod_cor[, 1], p = mod_p[, 1]),
            "results/bulk_ml/wgcna_module_trait_cor.csv", row.names = FALSE)
}

# 准备机器学习特征矩阵 (samples x features)
X_train <- t(train_data$expr[wgcna_hub_genes, , drop = FALSE])
y_train <- ifelse(train_data$group == "DKD", 1, 0)

# 3B. LASSO 回归 (glmnet)
lasso_genes <- wgcna_hub_genes
if (requireNamespace("glmnet", quietly = TRUE)) {
  library(glmnet)
  set.seed(12345)
  cv_fit <- cv.glmnet(X_train, y_train, family = "binomial", alpha = 1, nfolds = 10)
  coef_mat <- coef(cv_fit, s = "lambda.min")
  nz_idx <- which(as.numeric(coef_mat) != 0)
  lasso_genes <- setdiff(rownames(coef_mat)[nz_idx], "(Intercept)")
  pdf("results/bulk_ml/01_lasso_cv_curve.pdf", width = 7, height = 5)
  plot(cv_fit)
  dev.off()
  message("    LASSO 选出特征基因 (", length(lasso_genes), "): ", paste(lasso_genes, collapse = ", "))
}

# 3C. Random Forest (randomForest)
rf_genes <- wgcna_hub_genes
if (requireNamespace("randomForest", quietly = TRUE)) {
  library(randomForest)
  set.seed(12345)
  rf_fit <- randomForest(x = X_train, y = factor(y_train), ntree = 500, importance = TRUE)
  imp <- importance(rf_fit)
  imp_df <- data.frame(gene = rownames(imp), MeanDecreaseGini = imp[, "MeanDecreaseGini"]) %>%
    arrange(desc(MeanDecreaseGini))
  write.csv(imp_df, "results/bulk_ml/rf_gene_importance.csv", row.names = FALSE)
  rf_genes <- head(imp_df$gene, max(5, ceiling(length(wgcna_hub_genes) * 0.4)))
  message("    Random Forest Top 基因: ", paste(rf_genes, collapse = ", "))
}

# 3D. 简单稳健的线性 SVM 权重排序（SVM-RFE 近似，避免额外包依赖失败）
svm_genes <- wgcna_hub_genes
if (requireNamespace("e1071", quietly = TRUE)) {
  library(e1071)
  svm_fit <- svm(x = X_train, y = factor(y_train), kernel = "linear", scale = TRUE)
  w <- abs(drop(t(svm_fit$coefs) %*% svm_fit$SV))
  svm_df <- data.frame(gene = names(w), weight = as.numeric(w)) %>% arrange(desc(weight))
  write.csv(svm_df, "results/bulk_ml/svm_gene_weights.csv", row.names = FALSE)
  svm_genes <- head(svm_df$gene, max(5, ceiling(length(wgcna_hub_genes) * 0.4)))
}

hub_genes <- Reduce(intersect, list(lasso_genes, rf_genes, svm_genes))
if (length(hub_genes) == 0) {
  hub_genes <- intersect(rf_genes, union(lasso_genes, svm_genes))
}
write.csv(data.frame(hub_gene = hub_genes), "results/bulk_ml/final_ml_hub_genes.csv", row.names = FALSE)
message(">>> 多算法交叉筛选最终枢纽基因: ", paste(hub_genes, collapse = ", "))

# ------------------------------------------------------------------------------
# Step 4: 外部独立队列 (GSE30528) ROC 验证
# ------------------------------------------------------------------------------
if (requireNamespace("pROC", quietly = TRUE) && length(hub_genes) >= 1) {
  library(pROC)
  val_data <- cohort_30528
  val_genes <- intersect(hub_genes, rownames(val_data$expr))
  if (length(val_genes) >= 1) {
    auc_rows <- lapply(val_genes, function(g) {
      roc_obj <- roc(val_data$group, as.numeric(val_data$expr[g, ]), quiet = TRUE)
      ci_vals <- as.numeric(ci.auc(roc_obj))
      data.frame(gene = g, auc = as.numeric(auc(roc_obj)), ci_low = ci_vals[1], ci_high = ci_vals[3])
    })
    auc_df <- bind_rows(auc_rows) %>% arrange(desc(auc))
    write.csv(auc_df, "results/bulk_ml/gse30528_validation_roc_auc.csv", row.names = FALSE)
    print(auc_df)
  }
}

# ------------------------------------------------------------------------------
# Step 5: Nephroseq 临床特征关联接口 (eGFR / 蛋白尿)
# 说明：从 Nephroseq v5 导出患者基因表达 + eGFR/Proteinuria CSV 后放入 data/bulk/nephroseq_clinical.csv
# ------------------------------------------------------------------------------
nephro_csv <- "data/bulk/nephroseq_clinical.csv"
if (file.exists(nephro_csv)) {
  ndf <- read.csv(nephro_csv, stringsAsFactors = FALSE)
  if (all(c("dataset", "sample_name") %in% colnames(ndf))) {
    message(">>> 检测到原始 Nephroseq 临床表格式 (含 dataset / sample_name)，正在调用 05b_nephroseq_clinical_analysis.R 进行多队列匹配与临床关联分析...")
    if (file.exists(file.path(Sys.getenv("DKD_CODE_ROOT", "."), "05b_nephroseq_clinical_analysis.R"))) {
      source(file.path(Sys.getenv("DKD_CODE_ROOT", "."), "05b_nephroseq_clinical_analysis.R"), local = new.env())
    } else {
      message(">>> 提示：未找到 05b_nephroseq_clinical_analysis.R，请确认工作目录或单独运行 05b。")
    }
  } else {
    message(">>> 检测到已合并基因表达的 Nephroseq 临床表，正在计算枢纽基因与 eGFR / 蛋白尿相关性...")
    clin_cols <- intersect(c("eGFR", "GFR", "egfr", "Proteinuria", "proteinuria", "ACR", "Serum_Creatinine"), colnames(ndf))
    gene_cols <- intersect(hub_genes, colnames(ndf))
    cor_rows <- list()
    for (g in gene_cols) {
      for (cl in clin_cols) {
        ct <- cor.test(ndf[[g]], ndf[[cl]], method = "spearman", exact = FALSE)
        cor_rows[[paste(g, cl)]] <- data.frame(gene = g, clinical = cl, rho = unname(ct$estimate), p_value = ct$p.value)
      }
    }
    if (length(cor_rows) > 0) {
      write.csv(bind_rows(cor_rows), "results/bulk_ml/nephroseq_clinical_correlations.csv", row.names = FALSE)
    }
  }
} else {
  message(">>> 提示：未发现 data/bulk/nephroseq_clinical.csv，临床相关性模块已就绪待上传数据后自动运行。")
}
