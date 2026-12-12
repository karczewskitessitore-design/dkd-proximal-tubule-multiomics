#!/usr/bin/env python3
# ==============================================================================
# 06b_gse195460_snatac_accessibility.py
# 作用 (Figure 6B)：
#   1) 基于 UCSC hg38 ncbiRefSeqCurated 构建人类基因启动子 (TSS±2.5kb) 与基因体坐标
#   2) 流式读取 GSE195460 13 例人类 T2D DKD snATAC-seq filtered_peak_bc_matrix.h5
#      (Control1-6, DN1-7)，无需爆内存即可完成全基因组顺式染色质开放性定量
#   3) 提取全肾 & PT 富集核（LRP2/CUBN/SLC34A1 位点开放）中枢纽/脂质/衰老/TF 基因启动子+基因体
#      开放性 (CPM & log2CPM)，进行 DN (n=7) vs Control (n=6) 统计检验
#   4) 计算关键基因 TSS±50 kb (1 kb bin) 平均染色质覆盖度轨迹并绘制对比图
# 运行：python 06b_gse195460_snatac_accessibility.py
# ==============================================================================

import os
import re
import gc
import gzip
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats
import matplotlib.pyplot as plt
import seaborn as sns

MO_DIR = "data/multiomics/GSE195460"
OUT_DIR = "results/regulon_drug"
REFSEQ_GZ = "data/genesets/ucsc_refseq_genes.txt.gz"
os.makedirs(OUT_DIR, exist_ok=True)


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    out = np.ones(n, dtype=float)
    valid = np.isfinite(p)
    if valid.sum() == 0:
        return out
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * len(pv) / np.arange(1, len(pv) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    tmp = np.ones_like(pv)
    tmp[order] = adj
    out[valid] = tmp
    return out


def build_hg38_gene_table(refseq_gz):
    if not os.path.exists(refseq_gz):
        raise FileNotFoundError(f"缺少 UCSC hg38 基因注释文件: {refseq_gz}")
    valid_chroms = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
    records = {}
    with gzip.open(refseq_gz, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 13:
                continue
            chrom, strand, tx_start, tx_end, sym = cols[2], cols[3], int(cols[4]), int(cols[5]), cols[12]
            if chrom not in valid_chroms or not sym or sym == "none":
                continue
            tss = tx_start if strand == "+" else tx_end
            if sym not in records:
                records[sym] = [chrom, strand, tx_start, tx_end, tss]
            else:
                # 同一基因保留同一主染色体上的最宽基因体与最上游 TSS
                if records[sym][0] == chrom:
                    records[sym][2] = min(records[sym][2], tx_start)
                    records[sym][3] = max(records[sym][3], tx_end)
                    if strand == "+":
                        records[sym][4] = min(records[sym][4], tss)
                    else:
                        records[sym][4] = max(records[sym][4], tss)
    gdf = pd.DataFrame([
        {
            "gene": k, "chrom": v[0], "strand": v[1],
            "gene_start": v[2], "gene_end": v[3], "tss": v[4],
            "reg_start": max(0, min(v[2], v[4] - 2500)),
            "reg_end": max(v[3], v[4] + 2500),
            "prom_start": max(0, v[4] - 2500),
            "prom_end": v[4] + 2500,
        }
        for k, v in records.items()
    ])
    return gdf


print(">>> [1/4] 构建 UCSC hg38 基因启动子+基因体坐标表...")
gene_df = build_hg38_gene_table(REFSEQ_GZ)
print(f"    已解析标准 hg38 基因数: {len(gene_df)}")

hub_genes = ["LPCAT3", "SLCO2A1", "PRKCZ", "LRRC8B", "PTGS2", "CPT1A", "PPARGC1A", "FN1"]
mech_genes = [
    "ACSL4", "ALOX5", "PPARG", "CDKN1A", "HAVCR1", "VCAM1",
    "RORA", "PTGER3", "CYSLTR1", "PPARA", "VDR", "COL1A1", "ACTA2", "TGFB1"
]
tf_csv = os.path.join(OUT_DIR, "gse195460_tf_regulon_activities.csv")
top_tfs = []
if os.path.exists(tf_csv):
    tf_df = pd.read_csv(tf_csv)
    top_tfs = tf_df[tf_df["fdr"] < 0.05].head(10)["tf"].tolist()
    if len(top_tfs) < 6:
        top_tfs = tf_df.head(8)["tf"].tolist()

track_loci = [g for g in ["LPCAT3", "FN1", "ALOX5", "ACSL4", "SLCO2A1", "CDKN1A", "VCAM1", "HAVCR1"] if g in set(gene_df["gene"])]
target_genes = list(dict.fromkeys(hub_genes + mech_genes + top_tfs))

# 索引基因表便于按染色体快速重叠检索
genes_by_chrom = {}
for chrom, sub in gene_df.groupby("chrom"):
    genes_by_chrom[chrom] = (
        sub["gene"].values,
        sub["reg_start"].values,
        sub["reg_end"].values,
    )
gene_to_idx = {g: i for i, g in enumerate(gene_df["gene"].values)}
n_genes = len(gene_df)

track_info = gene_df.set_index("gene").loc[track_loci][["chrom", "tss", "strand"]]

pt_gate_idx = [gene_to_idx[g] for g in ["LRP2", "CUBN", "SLC34A1"] if g in gene_to_idx]

atac_files = sorted([f for f in os.listdir(MO_DIR) if f.endswith("filtered_peak_bc_matrix.h5")])
if len(atac_files) == 0:
    raise FileNotFoundError(f"未在 {MO_DIR} 找到 filtered_peak_bc_matrix.h5")

print(f">>> [2/4] 流式处理 GSE195460 snATAC-seq ({len(atac_files)} 例样本)...")

qc_rows = []
whole_log2cpm = {}
pt_log2cpm = {}
track_profiles = {g: {} for g in track_loci}

for fn in atac_files:
    m = re.search(r"(Control\d+|DN\d+)", fn, flags=re.IGNORECASE)
    sample_id = m.group(1) if m else fn.replace("_filtered_peak_bc_matrix.h5", "")
    cond = "Control" if "control" in sample_id.lower() else "DKD"

    fpath = os.path.join(MO_DIR, fn)
    with h5py.File(fpath, "r") as f:
        shape = tuple(f["matrix/shape"][:])  # (n_peaks, n_cells)
        data = f["matrix/data"][:]
        indices = f["matrix/indices"][:]
        indptr = f["matrix/indptr"][:]
        raw_peaks = [x.decode("utf-8", errors="ignore") for x in f["matrix/features/id"][:]]

    peak_mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    n_raw_nuclei = shape[1]
    cell_totals = np.asarray(peak_mat.sum(axis=0)).ravel()
    keep_cells = cell_totals >= 1000
    peak_mat = peak_mat[:, keep_cells]
    cell_totals = cell_totals[keep_cells]
    n_qc_nuclei = int(keep_cells.sum())
    median_frags = float(np.median(cell_totals)) if n_qc_nuclei > 0 else 0.0

    # 解析 Peak 区间 (chr:start-end)
    p_chroms = []
    p_starts = np.zeros(len(raw_peaks), dtype=np.int64)
    p_ends = np.zeros(len(raw_peaks), dtype=np.int64)
    for pi, pk in enumerate(raw_peaks):
        parts = pk.replace("-", ":").split(":")
        if len(parts) >= 3:
            p_chroms.append(parts[0])
            p_starts[pi] = int(parts[1])
            p_ends[pi] = int(parts[2])
        else:
            p_chroms.append("")
    p_chroms = np.array(p_chroms, dtype=object)

    # 构建稀疏 Gene x Peak 映射矩阵（重叠即可）
    rows_g, cols_p = [], []
    for chrom, (g_names, g_starts, g_ends) in genes_by_chrom.items():
        p_idx = np.where(p_chroms == chrom)[0]
        if len(p_idx) == 0:
            continue
        ps = p_starts[p_idx]
        pe = p_ends[p_idx]
        for gi in range(len(g_names)):
            ov = (pe >= g_starts[gi]) & (ps <= g_ends[gi])
            if np.any(ov):
                matched_p = p_idx[ov]
                g_global = gene_to_idx[g_names[gi]]
                rows_g.extend([g_global] * len(matched_p))
                cols_p.extend(matched_p.tolist())

    G_map = sparse.csr_matrix(
        (np.ones(len(rows_g), dtype=np.float32), (rows_g, cols_p)),
        shape=(n_genes, len(raw_peaks))
    )
    gene_cell_mat = G_map @ peak_mat  # (n_genes x n_qc_nuclei)

    # Whole-kidney CPM
    whole_sum = np.asarray(gene_cell_mat.sum(axis=1)).ravel()
    total_reads_all = float(cell_totals.sum())
    whole_cpm = whole_sum / (total_reads_all / 1e6)
    whole_log2cpm[sample_id] = pd.Series(np.log2(whole_cpm + 1.0), index=gene_df["gene"].values)

    # PT-enriched nuclei（LRP2 / CUBN / SLC34A1 位点任一开放 > 0）
    pt_score = np.asarray(gene_cell_mat[pt_gate_idx, :].sum(axis=0)).ravel()
    is_pt_atac = pt_score > 0
    n_pt_atac = int(is_pt_atac.sum())
    if n_pt_atac >= 20:
        pt_sum = np.asarray(gene_cell_mat[:, is_pt_atac].sum(axis=1)).ravel()
        pt_reads = float(cell_totals[is_pt_atac].sum())
        pt_cpm = pt_sum / (pt_reads / 1e6)
        pt_log2cpm[sample_id] = pd.Series(np.log2(pt_cpm + 1.0), index=gene_df["gene"].values)

    # 计算关键位点 TSS ± 50 kb 的 1 kb bin CPM 覆盖度（PT 富集与全肾）
    peak_cpm_whole = np.asarray(peak_mat.sum(axis=1)).ravel() / (total_reads_all / 1e6)
    for lg, trow in track_info.iterrows():
        c_name, tss = trow["chrom"], int(trow["tss"])
        win_start, win_end = tss - 50000, tss + 50000
        bins = np.zeros(100, dtype=float)  # 100 bins of 1 kb: [-50kb, +50kb)
        p_idx = np.where((p_chroms == c_name) & (p_ends >= win_start) & (p_starts <= win_end))[0]
        for pi in p_idx:
            mid = 0.5 * (p_starts[pi] + p_ends[pi])
            b = int((mid - win_start) // 1000)
            if 0 <= b < 100:
                bins[b] += peak_cpm_whole[pi]
        track_profiles[lg][sample_id] = bins

    qc_rows.append({
        "sample_id": sample_id,
        "condition": cond,
        "n_raw_nuclei": n_raw_nuclei,
        "n_qc_nuclei": n_qc_nuclei,
        "median_peaks_per_nucleus": median_frags,
        "n_pt_accessible_nuclei": n_pt_atac,
        "pct_pt_accessible": n_pt_atac / n_qc_nuclei * 100.0 if n_qc_nuclei > 0 else 0.0,
        "n_mapped_peaks": len(set(cols_p)),
    })
    print(f"    {sample_id:10s} ({cond:7s}): raw={n_raw_nuclei:5d} -> qc={n_qc_nuclei:5d} | "
          f"PT_ATAC={n_pt_atac:4d} ({n_pt_atac/max(1,n_qc_nuclei)*100:4.1f}%) | mapped_peaks={len(set(cols_p))}", flush=True)

    del peak_mat, gene_cell_mat, G_map
    gc.collect()

qc_df = pd.DataFrame(qc_rows).sort_values(["condition", "sample_id"])
qc_df.to_csv(os.path.join(OUT_DIR, "gse195460_snatac_sample_qc.csv"), index=False)

# ------------------------------------------------------------------------------
# Step 3: DN (n=7) vs Control (n=6) 基因染色质开放性检验
# ------------------------------------------------------------------------------
print(">>> [3/4] 检验 DN (n=7) vs Control (n=6) 枢纽/脂质/衰老/TF 位点开放性差异...")
dn_ids = qc_df[qc_df["condition"] == "DKD"]["sample_id"].tolist()
ct_ids = qc_df[qc_df["condition"] == "Control"]["sample_id"].tolist()

def run_diff_table(mat_dict, compartment_label):
    df_mat = pd.DataFrame(mat_dict)
    avail_dn = [s for s in dn_ids if s in df_mat.columns]
    avail_ct = [s for s in ct_ids if s in df_mat.columns]
    rows = []
    for g in [x for x in target_genes if x in df_mat.index]:
        v_dn = df_mat.loc[g, avail_dn].values.astype(float)
        v_ct = df_mat.loc[g, avail_ct].values.astype(float)
        _, p_mw = stats.mannwhitneyu(v_dn, v_ct, alternative="two-sided")
        t_st, p_tt = stats.ttest_ind(v_dn, v_ct, equal_var=False)
        rows.append({
            "compartment": compartment_label,
            "gene": g,
            "n_Control": len(avail_ct),
            "n_DN": len(avail_dn),
            "mean_Control_log2CPM": float(v_ct.mean()),
            "mean_DN_log2CPM": float(v_dn.mean()),
            "log2FC": float(v_dn.mean() - v_ct.mean()),
            "t_stat": float(t_st),
            "p_ttest": float(p_tt),
            "p_mannwhitney": float(p_mw),
        })
    res = pd.DataFrame(rows)
    res["fdr_ttest"] = bh_fdr(res["p_ttest"].values)
    res["fdr_mw"] = bh_fdr(res["p_mannwhitney"].values)
    return res

acc_whole = run_diff_table(whole_log2cpm, "Whole_Kidney_ATAC")
acc_pt = run_diff_table(pt_log2cpm, "PT_Enriched_ATAC")
acc_all = pd.concat([acc_whole, acc_pt], ignore_index=True).sort_values(["compartment", "p_ttest"])
acc_csv = os.path.join(OUT_DIR, "gse195460_snatac_gene_accessibility_DN_vs_Control.csv")
acc_all.to_csv(acc_csv, index=False)

print("    PT_Enriched_ATAC 显著差异位点 (p < 0.05):")
print(acc_pt[acc_pt["p_ttest"] < 0.05][["gene", "mean_Control_log2CPM", "mean_DN_log2CPM", "log2FC", "p_ttest", "fdr_ttest"]].to_string(index=False))

# ------------------------------------------------------------------------------
# Step 4: 生成 Figure 6B 染色质开放性对比图与位点覆盖度轨迹图
# ------------------------------------------------------------------------------
print(">>> [4/4] 生成 snATAC 染色质开放性可视化图表...")
pt_mat = pd.DataFrame(pt_log2cpm)
show_genes = [g for g in ["LPCAT3", "FN1", "ALOX5", "ACSL4", "SLCO2A1", "CDKN1A", "VCAM1", "HAVCR1", "PPARG", "CPT1A"] + top_tfs[:4] if g in pt_mat.index]
show_genes = list(dict.fromkeys(show_genes))

plot_rows = []
for g in show_genes:
    for sid in pt_mat.columns:
        cond = "DN (n=7)" if sid in dn_ids else "Control (n=6)"
        plot_rows.append({"gene": g, "sample_id": sid, "condition": cond, "log2CPM": float(pt_mat.loc[g, sid])})
plot_df = pd.DataFrame(plot_rows)

# 标准化 Z-score 用于多基因紧凑箱线图对比
plot_df["z_score"] = plot_df.groupby("gene")["log2CPM"].transform(lambda x: (x - x.mean()) / (x.std() + 1e-8))
plt.figure(figsize=(13, 5.5))
sns.boxplot(data=plot_df, x="gene", y="z_score", hue="condition", palette={"Control (n=6)": "#4c72b0", "DN (n=7)": "#dd8452"})
plt.axhline(0, color="grey", linestyle="--", linewidth=0.7)
plt.xticks(rotation=30, ha="right")
plt.title("GSE195460 snATAC-seq Chromatin Accessibility in PT-Enriched Nuclei (DN vs Control)")
plt.ylabel("Gene Cis-Accessibility (Row Z-score of log2 CPM)")
plt.xlabel("")
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "03_gse195460_snatac_hub_accessibility.pdf"), dpi=300)
plt.close()

# 绘制关键位点 TSS ± 50 kb 染色质轨迹图 (mean ± SE)
x_kb = np.arange(-50, 50) + 0.5
n_loci = len(track_loci)
ncols = 4
nrows = int(np.ceil(n_loci / ncols))
fig, axes = plt.subplots(nrows, ncols, figsize=(16, 3.8 * nrows), squeeze=False)
for idx, lg in enumerate(track_loci):
    ax = axes[idx // ncols, idx % ncols]
    ctrl_arr = np.vstack([track_profiles[lg][s] for s in ct_ids if s in track_profiles[lg]])
    dn_arr = np.vstack([track_profiles[lg][s] for s in dn_ids if s in track_profiles[lg]])

    c_mean, c_se = ctrl_arr.mean(axis=0), ctrl_arr.std(axis=0) / np.sqrt(len(ctrl_arr))
    d_mean, d_se = dn_arr.mean(axis=0), dn_arr.std(axis=0) / np.sqrt(len(dn_arr))

    ax.plot(x_kb, c_mean, color="#4c72b0", label="Control (n=6)", linewidth=1.6)
    ax.fill_between(x_kb, c_mean - c_se, c_mean + c_se, color="#4c72b0", alpha=0.2)
    ax.plot(x_kb, d_mean, color="#d62728", label="DN (n=7)", linewidth=1.6)
    ax.fill_between(x_kb, d_mean - d_se, d_mean + d_se, color="#d62728", alpha=0.2)
    ax.axvline(0, color="black", linestyle="--", linewidth=0.8)
    ax.set_title(f"{lg} (TSS ± 50 kb)")
    ax.set_xlabel("Distance from TSS (kb)")
    ax.set_ylabel("Mean CPM")
    if idx == 0:
        ax.legend(fontsize=8)

for j in range(n_loci, nrows * ncols):
    axes[j // ncols, j % ncols].axis("off")

plt.suptitle("GSE195460 snATAC-seq Locus Coverage Tracks (Mean ± SE across Samples)", fontsize=13)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "04_gse195460_snatac_locus_tracks.pdf"), dpi=300)
plt.close()

print(">>> Figure 6B (GSE195460 snATAC-seq 染色质开放性与位点轨迹分析) 全部完成！")
