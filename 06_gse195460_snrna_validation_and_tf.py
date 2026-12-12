#!/usr/bin/env python3
# ==============================================================================
# 06_gse195460_snrna_validation_and_tf.py
# 作用 (Figure 6A)：
#   1) 流式读取 GSE195460 11 例人类 T2D DKD snRNA-seq .h5 文件 (Control1-6, DN1-5)
#   2) 验证 PT_Injured 比例扩张、SenMayo 衰老评分、Lipid_Perox_Score 及核心枢纽/脂质基因
#   3) 在样本级配对 Pseudobulk (PT_Injured vs PT_Healthy) 上计算差异基因
#   4) 使用 decoupler (ULM) + CollecTRI 推断驱动 PT 损伤与衰老的上游转录因子 (TF) Regulon，
#      并映射 TF -> 枢纽/脂质/衰老基因调控子网络
#   5) 联合 GSE131882 与 GSE195460 导出共识 CMap 检索特征基因清单
# 运行：python 06_gse195460_snrna_validation_and_tf.py
# ==============================================================================

import os
import re
import gc
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns
import decoupler as dc

MO_DIR = "data/multiomics/GSE195460"
OUT_DIR = "results/regulon_drug"
os.makedirs(OUT_DIR, exist_ok=True)


def load_gmt_genes(gmt_path):
    with open(gmt_path, "r", encoding="utf-8") as f:
        parts = f.readline().strip().split("\t")
    return list(dict.fromkeys(parts[2:]))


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


senmayo_all = load_gmt_genes("data/genesets/SAUL_SEN_MAYO.gmt")
pt_healthy_markers = ["LRP2", "CUBN", "SLC34A1", "SLC5A2"]
pt_injured_markers = ["VCAM1", "HAVCR1", "PROM1", "DCDC2"]
lipid_perox_genes = ["LPCAT3", "ACSL4", "ALOX5", "ALOX15", "PTGS2", "CD36", "FABP4", "PPARG"]
fibrosis_genes = ["COL1A1", "COL1A2", "COL3A1", "ACTA2", "FN1", "TGFB1"]

hub_genes = ["LPCAT3", "SLCO2A1", "PRKCZ", "LRRC8B", "PTGS2", "CPT1A", "PPARGC1A", "FN1"]
mech_genes = [
    "ACSL4", "ALOX5", "PPARG", "CDKN1A", "HAVCR1", "VCAM1",
    "RORA", "PTGER3", "CYSLTR1", "PPARA", "VDR", "COL1A1", "ACTA2", "TGFB1"
]
target_genes = list(dict.fromkeys(hub_genes + mech_genes))

h5_files = sorted([f for f in os.listdir(MO_DIR) if f.endswith("filtered_feature_bc_matrix.h5")])
if len(h5_files) == 0:
    raise FileNotFoundError(f"未在 {MO_DIR} 找到 filtered_feature_bc_matrix.h5")

print(f">>> [1/5] 流式处理 GSE195460 snRNA-seq ({len(h5_files)} 例样本)...")

qc_rows = []
pb_whole = {}
pb_pt_hlt = {}
pb_pt_inj = {}
cell_level_pt_rows = []

for fn in h5_files:
    m = re.search(r"(Control\d+|DN\d+)", fn, flags=re.IGNORECASE)
    sample_id = m.group(1) if m else fn.replace("_filtered_feature_bc_matrix.h5", "")
    cond = "Control" if "control" in sample_id.lower() else "DKD"

    fpath = os.path.join(MO_DIR, fn)
    ad = sc.read_10x_h5(fpath)
    ad.var_names_make_unique()
    n_raw = ad.n_obs

    ad.var["mt"] = ad.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    keep = (
        (ad.obs["n_genes_by_counts"] >= 400) &
        (ad.obs["n_genes_by_counts"] <= 6000) &
        (ad.obs["total_counts"] >= 500) &
        (ad.obs["total_counts"] <= 25000) &
        (ad.obs["pct_counts_mt"] < 5.0)
    )
    ad = ad[keep].copy()
    n_qc = ad.n_obs

    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)

    # 计算模块评分（保留全部基因用于基因级伪批量）
    for sname, glist in [
        ("PT_Healthy_score", pt_healthy_markers),
        ("PT_Injured_score", pt_injured_markers),
        ("SenMayo_Score", senmayo_all),
        ("Lipid_Perox_Score", lipid_perox_genes),
        ("Fibrosis_Score", fibrosis_genes),
    ]:
        use_g = [g for g in glist if g in ad.var_names]
        if len(use_g) >= 2:
            sc.tl.score_genes(ad, gene_list=use_g, score_name=sname, use_raw=False)
        else:
            ad.obs[sname] = 0.0

    # 提取关键 Marker 原始 log1p 表达用于 PT 谱系门控
    def gene_vec(g):
        if g in ad.var_names:
            v = ad[:, g].X
            return np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()
        return np.zeros(ad.n_obs)

    is_non_pt = (gene_vec("PTPRC") > 0) | (gene_vec("PECAM1") > 0) | (gene_vec("NPHS2") > 0)
    is_pt = (~is_non_pt) & (
        (ad.obs["PT_Healthy_score"].values > 0.20) |
        (gene_vec("LRP2") > 0) |
        (gene_vec("CUBN") > 0) |
        ((ad.obs["PT_Injured_score"].values > 0.25) & ((gene_vec("VCAM1") > 0) | (gene_vec("HAVCR1") > 0)))
    )
    is_pt_inj = is_pt & (
        (ad.obs["PT_Injured_score"].values > 0.20) &
        ((gene_vec("VCAM1") > 0) | (gene_vec("HAVCR1") > 0))
    )
    is_pt_hlt = is_pt & (~is_pt_inj)

    n_pt = int(is_pt.sum())
    n_pt_inj = int(is_pt_inj.sum())
    n_pt_hlt = int(is_pt_hlt.sum())
    pct_inj = (n_pt_inj / n_pt * 100.0) if n_pt > 0 else np.nan

    # 全肾 & PT Pseudobulk（mean log1p）
    X_mean_all = np.asarray(ad.X.mean(axis=0)).ravel()
    pb_whole[sample_id] = pd.Series(X_mean_all, index=ad.var_names)
    if n_pt_hlt >= 15:
        pb_pt_hlt[sample_id] = pd.Series(np.asarray(ad[is_pt_hlt].X.mean(axis=0)).ravel(), index=ad.var_names)
    if n_pt_inj >= 15:
        pb_pt_inj[sample_id] = pd.Series(np.asarray(ad[is_pt_inj].X.mean(axis=0)).ravel(), index=ad.var_names)

    # 保存 PT 亚群细胞评分均值用于出图
    if n_pt_hlt > 0:
        cell_level_pt_rows.append({
            "sample_id": sample_id, "condition": cond, "pt_state": "PT_Healthy",
            "n_cells": n_pt_hlt,
            "SenMayo_Score": float(ad.obs.loc[is_pt_hlt, "SenMayo_Score"].mean()),
            "Lipid_Perox_Score": float(ad.obs.loc[is_pt_hlt, "Lipid_Perox_Score"].mean()),
            "Fibrosis_Score": float(ad.obs.loc[is_pt_hlt, "Fibrosis_Score"].mean()),
        })
    if n_pt_inj > 0:
        cell_level_pt_rows.append({
            "sample_id": sample_id, "condition": cond, "pt_state": "PT_Injured",
            "n_cells": n_pt_inj,
            "SenMayo_Score": float(ad.obs.loc[is_pt_inj, "SenMayo_Score"].mean()),
            "Lipid_Perox_Score": float(ad.obs.loc[is_pt_inj, "Lipid_Perox_Score"].mean()),
            "Fibrosis_Score": float(ad.obs.loc[is_pt_inj, "Fibrosis_Score"].mean()),
        })

    qc_rows.append({
        "sample_id": sample_id,
        "condition": cond,
        "n_raw_nuclei": n_raw,
        "n_qc_nuclei": n_qc,
        "n_pt_nuclei": n_pt,
        "n_pt_healthy": n_pt_hlt,
        "n_pt_injured": n_pt_inj,
        "pct_pt_injured": pct_inj,
        "whole_SenMayo": float(ad.obs["SenMayo_Score"].mean()),
        "whole_LipidPerox": float(ad.obs["Lipid_Perox_Score"].mean()),
        "pt_SenMayo": float(ad.obs.loc[is_pt, "SenMayo_Score"].mean()) if n_pt > 0 else np.nan,
        "pt_LipidPerox": float(ad.obs.loc[is_pt, "Lipid_Perox_Score"].mean()) if n_pt > 0 else np.nan,
    })
    print(f"    {sample_id:10s} ({cond:7s}): raw={n_raw:5d} -> qc={n_qc:5d} | PT={n_pt:4d} (Inj={n_pt_inj:4d}, {pct_inj:5.1f}%)", flush=True)

    del ad
    gc.collect()

qc_df = pd.DataFrame(qc_rows).sort_values(["condition", "sample_id"])
qc_csv = os.path.join(OUT_DIR, "gse195460_snrna_sample_qc.csv")
qc_df.to_csv(qc_csv, index=False)

pt_summary_df = pd.DataFrame(cell_level_pt_rows)
pt_summary_df.to_csv(os.path.join(OUT_DIR, "gse195460_pt_subpopulation_scores.csv"), index=False)

# 样本级 DKD vs Control 统计比较
dkd_qc = qc_df[qc_df["condition"] == "DKD"]
ctrl_qc = qc_df[qc_df["condition"] == "Control"]
for col in ["pct_pt_injured", "pt_SenMayo", "pt_LipidPerox", "whole_SenMayo"]:
    u_stat, u_p = stats.mannwhitneyu(dkd_qc[col].dropna(), ctrl_qc[col].dropna(), alternative="two-sided")
    print(f"    [DN(n={len(dkd_qc)}) vs Ctrl(n={len(ctrl_qc)})] {col}: "
          f"Ctrl={ctrl_qc[col].median():.4f} vs DN={dkd_qc[col].median():.4f} (Mann-Whitney p={u_p:.4g})")

# ------------------------------------------------------------------------------
# Step 2: 配对 Pseudobulk 差异基因 (PT_Injured vs PT_Healthy)
# ------------------------------------------------------------------------------
print(">>> [2/5] 计算样本配对 Pseudobulk 差异基因 (PT_Injured vs PT_Healthy)...")
paired_samples = sorted(set(pb_pt_inj.keys()) & set(pb_pt_hlt.keys()))
print(f"    具备 >=15 细胞配对 PT_Injured & PT_Healthy 的样本数: {len(paired_samples)}")

mat_inj = pd.DataFrame({s: pb_pt_inj[s] for s in paired_samples})
mat_hlt = pd.DataFrame({s: pb_pt_hlt[s] for s in paired_samples})
common_genes = mat_inj.index.intersection(mat_hlt.index)
mat_inj = mat_inj.loc[common_genes]
mat_hlt = mat_hlt.loc[common_genes]

# 仅保留在至少 3 个样本中有表达的基因
keep_g = (mat_inj.max(axis=1) > 0.02) | (mat_hlt.max(axis=1) > 0.02)
mat_inj = mat_inj.loc[keep_g]
mat_hlt = mat_hlt.loc[keep_g]

diff = mat_inj.values - mat_hlt.values
t_vals, p_vals = stats.ttest_rel(mat_inj.values, mat_hlt.values, axis=1, nan_policy="omit")
mean_inj = mat_inj.mean(axis=1).values
mean_hlt = mat_hlt.mean(axis=1).values
log2fc = (mean_inj - mean_hlt) / np.log(2.0)

deg_df = pd.DataFrame({
    "gene": mat_inj.index,
    "mean_PT_Injured": mean_inj,
    "mean_PT_Healthy": mean_hlt,
    "log2FC_approx": log2fc,
    "t_stat": t_vals,
    "p_value": p_vals,
}).dropna(subset=["t_stat"])
deg_df["fdr"] = bh_fdr(deg_df["p_value"].values)
deg_df = deg_df.sort_values("t_stat", ascending=False)

deg_csv = os.path.join(OUT_DIR, "gse195460_pt_injured_vs_healthy_deg.csv")
deg_df.to_csv(deg_csv, index=False)
print(f"    配对 DEG 基因总数: {len(deg_df)} | FDR < 0.05 基因数: {(deg_df['fdr'] < 0.05).sum()}")

# 同时检验全肾 Pseudobulk DN (n=5) vs Control (n=6) 在目标基因上的差异
mat_whole = pd.DataFrame(pb_whole)
whole_rows = []
for g in [x for x in target_genes if x in mat_whole.index]:
    v_dn = mat_whole.loc[g, dkd_qc["sample_id"]].values
    v_ct = mat_whole.loc[g, ctrl_qc["sample_id"]].values
    _, pw = stats.mannwhitneyu(v_dn, v_ct, alternative="two-sided")
    whole_rows.append({
        "gene": g, "mean_Ctrl": float(v_ct.mean()), "mean_DN": float(v_dn.mean()),
        "diff": float(v_dn.mean() - v_ct.mean()), "p_value": float(pw)
    })
whole_target_df = pd.DataFrame(whole_rows).sort_values("p_value")
whole_target_df.to_csv(os.path.join(OUT_DIR, "gse195460_whole_kidney_target_genes_DN_vs_Ctrl.csv"), index=False)

# ------------------------------------------------------------------------------
# Step 3: decoupler (ULM) + CollecTRI 上游转录因子活性推断
# ------------------------------------------------------------------------------
print(">>> [3/5] 运行 decoupler (ULM) + CollecTRI 上游转录因子调控推断...")
try:
    collectri_net = dc.op.collectri(organism="human", remove_complexes=False)
except Exception as e:
    print(f"    dc.op.collectri 获取失败 ({e})，回退 OmniPath URL 直连...")
    url = "https://omnipathdb.org/interactions?datasets=collectri&organisms=9606&genesymbols=yes&fields=sources,references"
    op_df = pd.read_csv(url, sep="\t")
    collectri_net = pd.DataFrame({
        "source": op_df["source_genesymbol"],
        "target": op_df["target_genesymbol"],
        "weight": np.where(op_df["is_inhibition"] == 1, -1.0, 1.0)
    })

stat_mat = pd.DataFrame([deg_df.set_index("gene")["t_stat"].to_dict()], index=["PT_Injured_vs_Healthy"])
tf_acts, tf_pvals = dc.mt.ulm(data=stat_mat, net=collectri_net, tmin=5)

tf_res = pd.DataFrame({
    "tf": tf_acts.columns,
    "ulm_score": tf_acts.iloc[0].values,
    "p_value": tf_pvals.iloc[0].values,
})
tf_res["fdr"] = bh_fdr(tf_res["p_value"].values)
tf_res = tf_res.sort_values("ulm_score", ascending=False)
tf_csv = os.path.join(OUT_DIR, "gse195460_tf_regulon_activities.csv")
tf_res.to_csv(tf_csv, index=False)
print(f"    推断人类 TF 数量: {len(tf_res)} | FDR < 0.05 显著 TF: {(tf_res['fdr'] < 0.05).sum()}")
print("    Top 10 激活 TF:", tf_res.head(10)[["tf", "ulm_score", "fdr"]].to_string(index=False))

# 映射显著 TF -> 枢纽/脂质/衰老目标基因调控边
sig_tfs = set(tf_res.loc[tf_res["fdr"] < 0.05, "tf"])
if len(sig_tfs) < 10:
    sig_tfs = set(tf_res.loc[tf_res["p_value"] < 0.05, "tf"])

w_col = "weight" if "weight" in collectri_net.columns else ("mor" if "mor" in collectri_net.columns else None)
hub_tf_edges = collectri_net[
    collectri_net["source"].isin(sig_tfs) & collectri_net["target"].isin(target_genes)
].copy()
hub_tf_edges = hub_tf_edges.merge(tf_res[["tf", "ulm_score", "fdr"]], left_on="source", right_on="tf", how="left")
hub_tf_edges = hub_tf_edges.sort_values(["fdr", "ulm_score"], ascending=[True, False])
hub_tf_edges.to_csv(os.path.join(OUT_DIR, "hub_gene_upstream_tf_network.csv"), index=False)
print(f"    已提取显著 TF -> 核心靶基因调控边: {len(hub_tf_edges)} 条")

# ------------------------------------------------------------------------------
# Step 4: 联合 GSE131882 与 GSE195460 导出共识 CMap 特征基因
# ------------------------------------------------------------------------------
print(">>> [4/5] 生成跨队列共识 CMap 药物重定位特征基因集...")
gse13_up_path = os.path.join(OUT_DIR, "cmap_up_150_genes.txt")
gse13_dn_path = os.path.join(OUT_DIR, "cmap_down_150_genes.txt")
gse13_up = set(open(gse13_up_path).read().splitlines()) if os.path.exists(gse13_up_path) else set()
gse13_dn = set(open(gse13_dn_path).read().splitlines()) if os.path.exists(gse13_dn_path) else set()

deg_sig = deg_df[deg_df["fdr"] < 0.05].copy()
up_cand = deg_sig[deg_sig["t_stat"] > 0].copy()
up_cand["in_gse131882"] = up_cand["gene"].isin(gse13_up)
up_joint = up_cand.sort_values(["in_gse131882", "t_stat"], ascending=[False, False]).head(150)["gene"].tolist()

dn_cand = deg_sig[deg_sig["t_stat"] < 0].copy()
dn_cand["in_gse131882"] = dn_cand["gene"].isin(gse13_dn)
dn_joint = dn_cand.sort_values(["in_gse131882", "t_stat"], ascending=[False, True]).head(150)["gene"].tolist()

with open(os.path.join(OUT_DIR, "cmap_up_150_genes_joint.txt"), "w") as f:
    f.write("\n".join(up_joint) + "\n")
with open(os.path.join(OUT_DIR, "cmap_down_150_genes_joint.txt"), "w") as f:
    f.write("\n".join(dn_joint) + "\n")

# ------------------------------------------------------------------------------
# Step 5: 输出 Figure 6A 与 TF 调控可视化 PDF
# ------------------------------------------------------------------------------
print(">>> [5/5] 输出 GSE195460 snRNA 验证与 TF 调控图表...")
fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))

# Panel A: % PT_Injured in DN vs Control
sns.boxplot(data=qc_df, x="condition", y="pct_pt_injured", ax=axes[0], palette={"Control": "#4c72b0", "DKD": "#dd8452"})
sns.stripplot(data=qc_df, x="condition", y="pct_pt_injured", ax=axes[0], color="black", size=5)
u_p1 = stats.mannwhitneyu(dkd_qc["pct_pt_injured"], ctrl_qc["pct_pt_injured"]).pvalue
axes[0].set_title(f"Injured PT Proportion (%)\n(Mann-Whitney p = {u_p1:.3g})")
axes[0].set_ylabel("% PT_Injured among PT nuclei")
axes[0].set_xlabel("")

# Panel B: SenMayo_Score in PT_Healthy vs PT_Injured across paired samples
sns.boxplot(data=pt_summary_df, x="pt_state", y="SenMayo_Score", hue="condition", ax=axes[1], palette={"Control": "#4c72b0", "DKD": "#dd8452"})
axes[1].set_title("SenMayo Score in GSE195460 PT Subsets")
axes[1].set_xlabel("")

# Panel C: Lipid_Perox_Score in PT_Healthy vs PT_Injured
sns.boxplot(data=pt_summary_df, x="pt_state", y="Lipid_Perox_Score", hue="condition", ax=axes[2], palette={"Control": "#4c72b0", "DKD": "#dd8452"})
axes[2].set_title("Lipid Peroxidation Score in GSE195460 PT")
axes[2].set_xlabel("")

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "01_gse195460_snrna_validation_plots.pdf"), dpi=300)
plt.close()

# TF 调控柱状图 + 靶基因调控热图
top_up_tf = tf_res.head(15)
top_dn_tf = tf_res.tail(15).iloc[::-1]
tf_bar = pd.concat([top_up_tf, top_dn_tf]).drop_duplicates("tf").sort_values("ulm_score")

fig, axes = plt.subplots(1, 2, figsize=(15, 6.5), gridspec_kw={"width_ratios": [1.0, 1.3]})
colors = ["#b2182b" if x > 0 else "#2166ac" for x in tf_bar["ulm_score"]]
axes[0].barh(tf_bar["tf"], tf_bar["ulm_score"], color=colors)
axes[0].axvline(0, color="black", linewidth=0.8)
axes[0].set_title("Top Activated & Repressed TFs\n(PT_Injured vs PT_Healthy, CollecTRI ULM)")
axes[0].set_xlabel("ULM Activity Score (t-stat)")

# 右侧：Top 显著 TF x 核心枢纽/脂质/衰老靶基因调控矩阵
if len(hub_tf_edges) > 0 and w_col is not None:
    top_tfs_hm = tf_res[tf_res["tf"].isin(hub_tf_edges["source"])].head(18)["tf"].tolist()
    hm_edges = hub_tf_edges[hub_tf_edges["source"].isin(top_tfs_hm)]
    piv = hm_edges.pivot_table(index="source", columns="target", values=w_col, aggfunc="mean", fill_value=0)
    piv = piv.loc[[t for t in top_tfs_hm if t in piv.index]]
    sns.heatmap(piv, cmap="RdBu_r", center=0, linewidths=0.4, ax=axes[1], cbar_kws={"label": "CollecTRI MoR"})
    axes[1].set_title("Upstream TFs -> Hub / Lipid / Senescence Targets")
    axes[1].set_xlabel("Target Genes")
    axes[1].set_ylabel("Transcription Factor")
else:
    axes[1].text(0.5, 0.5, "No significant TF-Target edges", ha="center", va="center")

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "02_upstream_tf_regulon_plot.pdf"), dpi=300)
plt.close()

print(">>> Figure 6A (GSE195460 snRNA 验证与上游 TF Regulon) 全部完成！")
