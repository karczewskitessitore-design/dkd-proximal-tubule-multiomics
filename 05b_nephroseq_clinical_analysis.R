# ==============================================================================
# 05b_nephroseq_clinical_analysis.R
# 作用 (Figure 5 临床验证与跨队列扩展)：
#   1) 将用户从 Nephroseq v5 导出的临床表 (data/bulk/nephroseq_clinical.csv)
#      精确对接至公开人肾微解剖转录组队列：
#      - Woroniecka Diabetes Glom  -> GSE30528 (n = 22, eGFR)
#      - Woroniecka Diabetes TubInt -> GSE30529 (n = 22, eGFR + DKD诊断外部ROC)
#      - Ju CKD TubInt             -> GSE104954 (n = 186 匹配子集, eGFR; 含全CKD与DN亚组)
#      - Schmid Diabetes TubInt    -> GSE104954 DN/MCD 交叉样本 (Proteinuria)
#   2) 计算 8 个机器学习枢纽基因 + 14 个单细胞脂质/衰老核心基因与 eGFR / Proteinuria
#      的 Spearman 相关性及 BH FDR 校正
#   3) 输出临床相关性汇总表、散点图、相关性热图及多队列联合 ROC 验证图 (results/bulk_ml/)
# 运行：Rscript 05b_nephroseq_clinical_analysis.R
# ==============================================================================

if (nzchar(Sys.getenv("DKD_RLIB"))) {
  .libPaths(c(Sys.getenv("DKD_RLIB"), .libPaths()))
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
})

dir.create("data/bulk", recursive = TRUE, showWarnings = FALSE)
dir.create("results/bulk_ml", recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)

nephro_csv <- "data/bulk/nephroseq_clinical.csv"
if (!file.exists(nephro_csv)) {
  stop("未找到 ", nephro_csv)
}
nq <- read.csv(nephro_csv, stringsAsFactors = FALSE)

hub_csv <- "results/bulk_ml/final_ml_hub_genes.csv"
primary_hubs <- if (file.exists(hub_csv)) {
  read.csv(hub_csv, stringsAsFactors = FALSE)$hub_gene
} else {
  c("LPCAT3", "SLCO2A1", "PRKCZ", "LRRC8B", "PTGS2", "CPT1A", "PPARGC1A", "FN1")
}

secondary_genes <- c(
  "ACSL4", "ALOX5", "PPARG", "CDKN1A", "HAVCR1", "VCAM1",
  "RORA", "PTGER3", "CYSLTR1", "PPARA", "VDR", "COL1A1", "ACTA2", "TGFB1"
)
target_genes <- unique(c(primary_hubs, secondary_genes))
message(">>> 目标检验基因共 ", length(target_genes), " 个（枢纽 8 个 + 机制验证 14 个）")

# ------------------------------------------------------------------------------
# Helper 1: 清洗 GPL571 GEO ExpressionSet（GSE30528 / GSE30529）
# ------------------------------------------------------------------------------
clean_gpl571_cohort <- function(gse_id) {
  cache_rds <- file.path("data/bulk", paste0(gse_id, "_cleaned.rds"))
  if (file.exists(cache_rds)) {
    obj <- readRDS(cache_rds)
    if (all(c("expr", "group", "pdata") %in% names(obj))) {
      return(obj)
    }
  }
  message(">>> 拉取并解析 GEO 队列: ", gse_id)
  es <- getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = "data/bulk")[[1]]
  expr <- exprs(es)
  pdata <- pData(es)
  fdata <- fData(es)

  if (max(expr, na.rm = TRUE) > 50) {
    expr <- log2(pmax(expr, 0) + 1)
  }
  sym_col <- grep("^Gene[ _\\.]*symbol$|^SYMBOL$", colnames(fdata), ignore.case = TRUE, value = TRUE)[1]
  syms <- trimws(sapply(strsplit(as.character(fdata[[sym_col]]), "///|;|,"), `[`, 1))
  keep <- !is.na(syms) & nzchar(syms) & syms != "---"
  expr <- expr[keep, , drop = FALSE]
  syms <- syms[keep]
  cnt_tbl <- as.numeric(table(syms)[unique(syms)])
  expr <- rowsum(expr, group = syms, reorder = FALSE) / cnt_tbl

  text_cols <- grep("title|source_name|characteristics", colnames(pdata), ignore.case = TRUE, value = TRUE)
  combined <- apply(pdata[, text_cols, drop = FALSE], 1, paste, collapse = " | ")
  group <- ifelse(
    grepl("control|normal|healthy|non[-_ ]?diabet|living donor", combined, ignore.case = TRUE),
    "Control",
    ifelse(grepl("diabet|dkd|dn|nephropathy", combined, ignore.case = TRUE), "DKD", NA_character_)
  )
  keep_s <- !is.na(group)
  out <- list(
    expr = expr[, keep_s, drop = FALSE],
    group = factor(group[keep_s], levels = c("Control", "DKD")),
    pdata = pdata[keep_s, , drop = FALSE]
  )
  saveRDS(out, cache_rds)
  return(out)
}

cohort_96804 <- readRDS("data/bulk/GSE96804_cleaned.rds")
cohort_30528 <- clean_gpl571_cohort("GSE30528")
cohort_30529 <- clean_gpl571_cohort("GSE30529")

# ------------------------------------------------------------------------------
# Step 1: 在 GSE30529 (Woroniecka TubInt) 上完成 8 个枢纽基因独立外部 ROC 验证
# ------------------------------------------------------------------------------
val_genes_30529 <- intersect(primary_hubs, rownames(cohort_30529$expr))
auc_rows_30529 <- lapply(val_genes_30529, function(g) {
  roc_obj <- roc(cohort_30529$group, as.numeric(cohort_30529$expr[g, ]), quiet = TRUE)
  ci_vals <- as.numeric(ci.auc(roc_obj))
  data.frame(gene = g, auc = as.numeric(auc(roc_obj)), ci_low = ci_vals[1], ci_high = ci_vals[3])
})
auc_df_30529 <- bind_rows(auc_rows_30529) %>% arrange(desc(auc))
write.csv(auc_df_30529, "results/bulk_ml/gse30529_tubint_validation_roc_auc.csv", row.names = FALSE)
message(">>> GSE30529 (TubInt) 外部 ROC 验证结果:")
print(auc_df_30529)

# ------------------------------------------------------------------------------
# Step 2: 匹配 Woroniecka Glom (GSE30528) 与 TubInt (GSE30529) 至 Nephroseq eGFR
# ------------------------------------------------------------------------------
match_woroniecka <- function(cohort_obj, nq_df, dataset_name) {
  sub_nq <- nq_df %>% filter(dataset == dataset_name)
  sub_nq$kid_num <- sub("^([0-9]+)_.*", "\\1", sub_nq$sample_name)
  geo_nums <- sub(".*Kidney ([0-9]+).*", "\\1", cohort_obj$pdata$title)

  idx <- match(geo_nums, sub_nq$kid_num)
  valid <- !is.na(idx)
  message(sprintf("    [%s] 样本精准匹配: %d / %d", dataset_name, sum(valid), ncol(cohort_obj$expr)))
  list(
    expr = cohort_obj$expr[, valid, drop = FALSE],
    clin = data.frame(
      sample_id = colnames(cohort_obj$expr)[valid],
      sample_name = sub_nq$sample_name[idx[valid]],
      group = as.character(cohort_obj$group[valid]),
      egfr = as.numeric(sub_nq$egfr[idx[valid]]),
      proteinuria = as.numeric(sub_nq$proteinuria[idx[valid]]),
      stringsAsFactors = FALSE
    )
  )
}

w_glom <- match_woroniecka(cohort_30528, nq, "Woroniecka Diabetes Glom")
w_tub  <- match_woroniecka(cohort_30529, nq, "Woroniecka Diabetes TubInt")

# ------------------------------------------------------------------------------
# Step 3: 解析并匹配 GSE104954 (ERCB TubInt) 至 Ju CKD TubInt (eGFR) 与 Schmid (Proteinuria)
# ------------------------------------------------------------------------------
load_gse104954 <- function() {
  cache_rds <- "data/bulk/GSE104954_cleaned.rds"
  if (file.exists(cache_rds)) {
    return(readRDS(cache_rds))
  }
  message(">>> 拉取并解析 GSE104954 (GPL22945 + GPL24120)...")
  glist <- getGEO("GSE104954", GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = "data/bulk")
  es1 <- glist[[1]]
  es2 <- glist[[2]]

  # 两平台均使用统一 Brainarray Entrez CDF 探针；结合 GPL22945 Symbol 与 org.Hs.eg.db 映射
  common_probes <- intersect(rownames(exprs(es1)), rownames(exprs(es2)))
  fd1 <- fData(es1)[common_probes, , drop = FALSE]
  syms <- trimws(as.character(fd1$Symbol))
  miss <- is.na(syms) | !nzchar(syms) | syms == "---"
  if (any(miss)) {
    entrez_ids <- sub("_at$", "", common_probes[miss])
    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db, keys = entrez_ids, column = "SYMBOL",
      keytype = "ENTREZID", multiVals = "first"
    )
    syms[miss] <- unname(mapped)
  }

  expr_comb <- cbind(exprs(es1)[common_probes, , drop = FALSE], exprs(es2)[common_probes, , drop = FALSE])
  keep <- !is.na(syms) & nzchar(syms) & syms != "---"
  expr_comb <- expr_comb[keep, , drop = FALSE]
  syms <- syms[keep]
  cnt_tbl <- as.numeric(table(syms)[unique(syms)])
  expr_sym <- rowsum(expr_comb, group = syms, reorder = FALSE) / cnt_tbl

  pd1 <- pData(es1)
  pd2 <- pData(es2)
  diag1 <- if ("diagnosis:ch1" %in% colnames(pd1)) pd1[["diagnosis:ch1"]] else ""
  diag2 <- if ("diagnosis:ch1" %in% colnames(pd2)) pd2[["diagnosis:ch1"]] else ""

  meta_df <- data.frame(
    geo_accession = c(rownames(pd1), rownames(pd2)),
    title = c(as.character(pd1$title), as.character(pd2$title)),
    platform = c(rep(annotation(es1), nrow(pd1)), rep(annotation(es2), nrow(pd2))),
    diagnosis = c(as.character(diag1), as.character(diag2)),
    stringsAsFactors = FALSE
  )
  rownames(meta_df) <- meta_df$geo_accession

  out <- list(expr = expr_sym, meta = meta_df)
  saveRDS(out, cache_rds)
  return(out)
}

gse104954 <- load_gse104954()

# 构建一致的标准化匹配键：H1-Tub-DN1 -> h1_dn1; H7-Tub-FSGS&MCD1104 -> h7_fsgs.mcd1104; LD -> stanford
normalize_ercb_geo_key <- function(title_vec) {
  k <- tolower(sub("^(H[0-9]+)-Tub-", "\\1_", title_vec))
  k <- gsub("&", ".", k, fixed = TRUE)
  k <- gsub("_ld([0-9]+)$", "_stanford\\1", k)
  return(k)
}

normalize_ju_nq_key <- function(sname_vec) {
  sapply(strsplit(sname_vec, "\\."), function(parts) {
    pref <- tolower(sub("Tub$", "", parts[1]))
    # 兼容 H7Tub.HGU133Plus2.FSGS.MCD1104.FSGS.MCD1104 这类重复后缀
    tail_str <- tolower(paste(parts[-c(1, 2)], collapse = "."))
    # 取最后一个有效片段，若末尾为 FSGS.MCD1104 则保留完整后缀
    if (grepl("fsgs\\.mcd", tail_str)) {
      m <- regmatches(tail_str, regexpr("fsgs\\.mcd[0-9]+", tail_str))
      return(paste0(pref, "_", m))
    }
    return(paste0(pref, "_", tolower(parts[length(parts)])))
  })
}

geo_keys_104954 <- normalize_ercb_geo_key(gse104954$meta$title)
ju_nq <- nq %>% filter(dataset == "Ju CKD TubInt")
ju_keys <- normalize_ju_nq_key(ju_nq$sample_name)

idx_ju <- match(geo_keys_104954, ju_keys)
valid_ju <- !is.na(idx_ju)

# 同时补充匹配 Schmid Diabetes TubInt 的 Proteinuria（位于 H1-Tub-DN*/MCD*）
sch_nq <- nq %>% filter(dataset == "Schmid Diabetes TubInt")
sch_keys <- tolower(paste0("h1_", sch_nq$sample_name))
idx_sch <- match(geo_keys_104954, sch_keys)

ju_matched_clin <- data.frame(
  sample_id = gse104954$meta$geo_accession[valid_ju],
  geo_title = gse104954$meta$title[valid_ju],
  platform = gse104954$meta$platform[valid_ju],
  diagnosis = gse104954$meta$diagnosis[valid_ju],
  ju_sample_name = ju_nq$sample_name[idx_ju[valid_ju]],
  egfr = as.numeric(ju_nq$egfr[idx_ju[valid_ju]]),
  proteinuria = as.numeric(sch_nq$proteinuria[idx_sch[valid_ju]]),
  stringsAsFactors = FALSE
)
ju_matched_clin$group <- ifelse(
  grepl("Diabetic nephropathy", ju_matched_clin$diagnosis, ignore.case = TRUE),
  "DKD",
  ifelse(grepl("living donor|healthy|normal", ju_matched_clin$diagnosis, ignore.case = TRUE), "Control", "Other_CKD")
)
ju_expr <- gse104954$expr[, ju_matched_clin$sample_id, drop = FALSE]

message(sprintf("    [Ju CKD TubInt / GSE104954] 匹配样本数: %d / %d (含 DN=%d, LivingDonor=%d, 蛋白尿样本=%d)",
                nrow(ju_matched_clin), nrow(ju_nq),
                sum(ju_matched_clin$group == "DKD"),
                sum(ju_matched_clin$group == "Control"),
                sum(!is.na(ju_matched_clin$proteinuria))))

# ------------------------------------------------------------------------------
# Step 4: 计算跨队列 Spearman 临床相关性 (eGFR & Proteinuria)
# ------------------------------------------------------------------------------
compute_cor_table <- function(expr_mat, clin_vec, cohort_label, trait_label, genes) {
  avail_genes <- intersect(genes, rownames(expr_mat))
  rows <- lapply(avail_genes, function(g) {
    x <- as.numeric(expr_mat[g, ])
    y <- as.numeric(clin_vec)
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 6) return(NULL)
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    data.frame(
      cohort = cohort_label,
      trait = trait_label,
      gene = g,
      gene_tier = ifelse(g %in% primary_hubs, "Primary_Hub", "Mechanism_Target"),
      n = sum(ok),
      rho = unname(ct$estimate),
      p_value = ct$p.value,
      stringsAsFactors = FALSE
    )
  })
  res <- bind_rows(rows)
  if (nrow(res) > 0) {
    res$fdr <- p.adjust(res$p_value, method = "BH")
  }
  return(res)
}

dn_idx <- ju_matched_clin$group == "DKD"
gpl24120_idx <- ju_matched_clin$platform == "GPL24120"

cor_all <- bind_rows(
  compute_cor_table(w_tub$expr, w_tub$clin$egfr, "Woroniecka_TubInt_GSE30529", "eGFR", target_genes),
  compute_cor_table(w_glom$expr, w_glom$clin$egfr, "Woroniecka_Glom_GSE30528", "eGFR", target_genes),
  compute_cor_table(ju_expr, ju_matched_clin$egfr, "Ju_CKD_TubInt_GSE104954_All", "eGFR", target_genes),
  compute_cor_table(ju_expr[, dn_idx, drop = FALSE], ju_matched_clin$egfr[dn_idx], "Ju_DKD_TubInt_GSE104954_DN", "eGFR", target_genes),
  compute_cor_table(ju_expr[, gpl24120_idx, drop = FALSE], ju_matched_clin$egfr[gpl24120_idx], "Ju_CKD_TubInt_GPL24120_Only", "eGFR", target_genes),
  compute_cor_table(ju_expr, ju_matched_clin$proteinuria, "Schmid_DKD_TubInt_GSE104954", "Proteinuria", target_genes)
)

write.csv(cor_all, "results/bulk_ml/nephroseq_egfr_proteinuria_correlations.csv", row.names = FALSE)
message(">>> 临床相关性统计完成！显著结果预览 (Primary_Hub & p < 0.05):")
print(cor_all %>% filter(gene_tier == "Primary_Hub", p_value < 0.05) %>% arrange(cohort, p_value))

# ------------------------------------------------------------------------------
# Step 5: 输出高质量图表 (散点图 / 热图 / 多队列 ROC)
# ------------------------------------------------------------------------------
plot_genes <- intersect(c("LPCAT3", "FN1", "SLCO2A1", "CPT1A", "ACSL4", "CDKN1A"), rownames(w_tub$expr))

make_scatter_df <- function(expr_mat, clin_df, trait_col, cohort_name, genes) {
  avail <- intersect(genes, rownames(expr_mat))
  bind_rows(lapply(avail, function(g) {
    val_y <- as.numeric(clin_df[[trait_col]])
    val_x <- as.numeric(expr_mat[g, ])
    ok <- is.finite(val_x) & is.finite(val_y)
    if (sum(ok) < 6) return(NULL)
    ct <- suppressWarnings(cor.test(val_x[ok], val_y[ok], method = "spearman", exact = FALSE))
    data.frame(
      cohort = cohort_name,
      gene = g,
      label = sprintf("%s\nrho=%.2f, p=%.2g", g, unname(ct$estimate), ct$p.value),
      expr = val_x[ok],
      trait_val = val_y[ok],
      group = clin_df$group[ok],
      stringsAsFactors = FALSE
    )
  }))
}

# 图 1：关键枢纽/脂质-衰老基因与 eGFR 散点图（三队列）
sc_egfr_df <- bind_rows(
  make_scatter_df(w_tub$expr, w_tub$clin, "egfr", "GSE30529 (Woroniecka TubInt, n=22)", plot_genes),
  make_scatter_df(w_glom$expr, w_glom$clin, "egfr", "GSE30528 (Woroniecka Glom, n=22)", plot_genes),
  make_scatter_df(ju_expr, ju_matched_clin, "egfr", sprintf("GSE104954 (Ju CKD TubInt, n=%d)", nrow(ju_matched_clin)), plot_genes)
)
if (nrow(sc_egfr_df) > 0) {
  pdf("results/bulk_ml/02_nephroseq_hub_egfr_scatterplots.pdf", width = 14, height = 6)
  for (coh in unique(sc_egfr_df$cohort)) {
    sub_df <- sc_egfr_df %>% filter(cohort == coh)
    p <- ggplot(sub_df, aes(x = expr, y = trait_val)) +
      geom_point(aes(color = group), size = 2.2, alpha = 0.85) +
      geom_smooth(method = "lm", se = TRUE, color = "#222222", linewidth = 0.7) +
      facet_wrap(~label, scales = "free_x", ncol = 3) +
      theme_bw() +
      labs(title = paste("Hub & Lipid-Senescence Genes vs eGFR -", coh),
           x = "Normalized Expression (log2)", y = "eGFR (ml/min/1.73m2)")
    print(p)
  }
  dev.off()
}

# 图 2：Schmid DKD TubInt (GSE104954) 与 Proteinuria 散点图
sc_prot_df <- make_scatter_df(ju_expr, ju_matched_clin, "proteinuria", "Schmid TubInt (GSE104954)", plot_genes)
if (nrow(sc_prot_df) > 0) {
  p_prot <- ggplot(sc_prot_df, aes(x = expr, y = trait_val)) +
    geom_point(aes(color = group), size = 2.5, alpha = 0.9) +
    geom_smooth(method = "lm", se = TRUE, color = "#222222", linewidth = 0.7) +
    facet_wrap(~label, scales = "free_x", ncol = 3) +
    theme_bw() +
    labs(title = "Hub & Lipid-Senescence Genes vs Proteinuria (GSE104954)",
         x = "Normalized Expression (log2)", y = "Proteinuria (g/24h)")
  ggsave("results/bulk_ml/03_nephroseq_proteinuria_scatterplots.pdf", p_prot, width = 12, height = 7)
}

# 图 3：跨队列临床相关性汇总热图
hm_df <- cor_all %>%
  filter(cohort %in% c("Woroniecka_TubInt_GSE30529", "Woroniecka_Glom_GSE30528",
                       "Ju_CKD_TubInt_GSE104954_All", "Ju_DKD_TubInt_GSE104954_DN",
                       "Schmid_DKD_TubInt_GSE104954")) %>%
  mutate(
    cohort_trait = paste0(cohort, "\n(", trait, ")"),
    sig_star = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ ""
    ),
    gene = factor(gene, levels = rev(target_genes))
  )

p_hm <- ggplot(hm_df, aes(x = cohort_trait, y = gene, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(sig_star != "", sprintf("%.2f%s", rho, sig_star), sprintf("%.2f", rho))), size = 3) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-1, 1)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(title = "Nephroseq Clinical Correlation Summary (Spearman rho)", x = "", y = "")
ggsave("results/bulk_ml/04_nephroseq_clinical_cor_heatmap.pdf", p_hm, width = 10, height = 9)

# 图 4：三队列联合 ROC 验证（GSE96804 Discovery, GSE30528 Glom, GSE30529 TubInt）
roc_genes_show <- intersect(c("FN1", "LPCAT3", "SLCO2A1", "CPT1A"), rownames(cohort_30529$expr))
cohorts_roc <- list(
  "GSE96804 (Discovery Glom, n=61)" = cohort_96804,
  "GSE30528 (Validation Glom, n=22)" = cohort_30528,
  "GSE30529 (Validation TubInt, n=22)" = cohort_30529
)

roc_plot_df <- bind_rows(lapply(names(cohorts_roc), function(cname) {
  coh <- cohorts_roc[[cname]]
  bind_rows(lapply(roc_genes_show, function(g) {
    if (!g %in% rownames(coh$expr)) return(NULL)
    r_obj <- roc(coh$group, as.numeric(coh$expr[g, ]), quiet = TRUE)
    data.frame(
      cohort = cname,
      gene = sprintf("%s (AUC=%.3f)", g, as.numeric(auc(r_obj))),
      fpr = 1 - r_obj$specificities,
      tpr = r_obj$sensitivities,
      stringsAsFactors = FALSE
    )
  }))
}))

if (nrow(roc_plot_df) > 0) {
  p_roc <- ggplot(roc_plot_df, aes(x = fpr, y = tpr, color = gene)) +
    geom_path(linewidth = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    facet_wrap(~cohort, ncol = 3) +
    theme_bw() +
    labs(title = "Multi-Cohort Diagnostic ROC Validation of Hub Genes",
         x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)")
  ggsave("results/bulk_ml/05_bulk_multi_cohort_roc.pdf", p_roc, width = 14, height = 5)
}

message(">>> Figure 5 Nephroseq 临床分析与跨队列 ROC 验证全部完成！")
