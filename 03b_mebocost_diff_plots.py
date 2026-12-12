#!/usr/bin/env python3
# ==============================================================================
# 03b_mebocost_diff_plots.py
# 作用：
#   1) 对比 DKD vs Control 的 MEBOCOST 代谢物通讯结果，计算差异通讯强度 (delta_score)
#   2) 聚焦脂质/脂肪酸/花生四烯酸/磷脂及发生显著变化的所有代谢物通讯对，
#      客观筛选核心 Sender -> Metabolite -> Sensor -> Receiver 轴
#   3) 输出差异通讯总表及多组高质量汇总图 (Figure 3)
# 运行：python 03b_mebocost_diff_plots.py
# ==============================================================================

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

OUT_DIR = "results/mebocost"
os.makedirs(OUT_DIR, exist_ok=True)

dkd_csv = os.path.join(OUT_DIR, "mebocost_commu_DKD.csv")
ctrl_csv = os.path.join(OUT_DIR, "mebocost_commu_Control.csv")

if not (os.path.exists(dkd_csv) and os.path.exists(ctrl_csv)):
    raise FileNotFoundError("未找到 DKD 或 Control 的 MEBOCOST 输出表，请先运行 03_run_mebocost.py。")

df_dkd = pd.read_csv(dkd_csv)
df_ctrl = pd.read_csv(ctrl_csv)


def detect_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None


sender_col = detect_col(df_dkd, ["Sender", "sender"])
receiver_col = detect_col(df_dkd, ["Receiver", "receiver"])
met_col = detect_col(df_dkd, ["Metabolite_Name", "Metabolite", "metabolite"])
sensor_col = detect_col(df_dkd, ["Sensor", "sensor"])
score_col = detect_col(df_dkd, ["Commu_Score", "Comms_Score", "commu_score", "score"])
fdr_col = detect_col(df_dkd, ["fdr", "permutation_test_fdr", "pval", "p_value"])

required = [sender_col, receiver_col, met_col, sensor_col, score_col]
if any(x is None for x in required):
    raise KeyError(f"无法自动识别 MEBOCOST 结果关键列，当前列名为: {list(df_dkd.columns)}")

key_cols = [sender_col, receiver_col] + (["Metabolite"] if "Metabolite" in df_dkd.columns else []) + [met_col, sensor_col]

dkd_sub = df_dkd[key_cols + [score_col] + ([fdr_col] if fdr_col else [])].copy()
dkd_sub = dkd_sub.rename(columns={score_col: "score_DKD", fdr_col: "fdr_DKD"} if fdr_col else {score_col: "score_DKD"})

ctrl_sub = df_ctrl[key_cols + [score_col] + ([fdr_col] if fdr_col else [])].copy()
ctrl_sub = ctrl_sub.rename(columns={score_col: "score_Control", fdr_col: "fdr_Control"} if fdr_col else {score_col: "score_Control"})

merged = pd.merge(dkd_sub, ctrl_sub, on=key_cols, how="outer")
merged["score_DKD"] = merged["score_DKD"].fillna(0.0)
merged["score_Control"] = merged["score_Control"].fillna(0.0)
merged["delta_score"] = merged["score_DKD"] - merged["score_Control"]
merged["log2FC_score"] = np.log2((merged["score_DKD"] + 1e-6) / (merged["score_Control"] + 1e-6))

if "fdr_DKD" in merged.columns:
    sig_mask = (merged["fdr_DKD"].fillna(1.0) < 0.05) | (merged["fdr_Control"].fillna(1.0) < 0.05)
    merged["sig_any"] = sig_mask
else:
    merged["sig_any"] = True

hmdb_candidates = [
    os.environ.get("MEBOCOST_HMDB_TSV", ""),
    os.path.expanduser("~/tools/MEBOCOST/data/mebocost_db/common/metabolite_annotation_HMDB_summary.tsv"),
]
hmdb_tsv = next((p for p in hmdb_candidates if p and os.path.exists(p)), None)

if hmdb_tsv and "Metabolite" in merged.columns:
    hmdb_df = pd.read_csv(hmdb_tsv, sep="\t")[["HMDB_ID", "super_class", "class", "sub_class"]].drop_duplicates("HMDB_ID")
    merged = merged.merge(hmdb_df, left_on="Metabolite", right_on="HMDB_ID", how="left")
    merged["is_lipid_related"] = merged["super_class"].astype(str).eq("Lipids and lipid-like molecules")
    print(f">>> 已按 HMDB super_class 精准标注脂质代谢物 ({hmdb_tsv})")
else:
    lipid_regex = (
        "lipid|arachidon|palmit|oleate|linole|cholesterol|prostaglandin|"
        "leukotriene|ceramide|sphingosine|glycerophospho|retinoic|steroid|eicosan"
    )
    merged["is_lipid_related"] = merged[met_col].astype(str).str.contains(lipid_regex, case=False, na=False)
merged["pair_label"] = (
    merged[sender_col].astype(str) + " -> " + merged[receiver_col].astype(str) +
    " | " + merged[met_col].astype(str) + " (" + merged[sensor_col].astype(str) + ")"
)

merged_sorted = merged.sort_values(by=["sig_any", "delta_score"], ascending=[False, False])
diff_csv = os.path.join(OUT_DIR, "mebocost_diff_DKD_vs_Control.csv")
merged_sorted.to_csv(diff_csv, index=False)
print(f">>> 已保存差异代谢物通讯总表 ({len(merged_sorted)} 条): {diff_csv}")

# 1. 细胞对之间显著通讯事件数量对比（Sender x Receiver 热图）
sig_dkd = dkd_sub[dkd_sub["fdr_DKD"] < 0.05] if "fdr_DKD" in dkd_sub.columns else dkd_sub
sig_ctrl = ctrl_sub[ctrl_sub["fdr_Control"] < 0.05] if "fdr_Control" in ctrl_sub.columns else ctrl_sub

cnt_dkd = sig_dkd.groupby([sender_col, receiver_col]).size().unstack(fill_value=0)
cnt_ctrl = sig_ctrl.groupby([sender_col, receiver_col]).size().unstack(fill_value=0)
all_cells = sorted(set(cnt_dkd.index) | set(cnt_dkd.columns) | set(cnt_ctrl.index) | set(cnt_ctrl.columns))
cnt_diff = cnt_dkd.reindex(index=all_cells, columns=all_cells, fill_value=0) - \
           cnt_ctrl.reindex(index=all_cells, columns=all_cells, fill_value=0)

plt.figure(figsize=(8, 6.5))
sns.heatmap(cnt_diff, cmap="RdBu_r", center=0, annot=True, fmt="d", linewidths=0.5)
plt.title("Differential mCCC Event Counts (DKD - Control)")
plt.xlabel("Receiver")
plt.ylabel("Sender")
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "01_mccc_diff_heatmap.pdf"), dpi=300)
plt.close()

# 2. Top 20 上调与脂质相关差异通讯轴气泡图（完全依据实际数据排序）
plot_df = merged_sorted[merged_sorted["sig_any"] & (merged_sorted["delta_score"] > 0)].copy()
lipid_top = plot_df[plot_df["is_lipid_related"]].head(20)
if len(lipid_top) < 5:
    print(">>> 提示：显著上调脂质关键词通讯不足 5 条，改用全部显著上调 Top 20 代谢物通讯轴绘图。")
    lipid_top = plot_df.head(20)

if len(lipid_top) > 0:
    lipid_top = lipid_top.iloc[::-1]
    plt.figure(figsize=(11, max(5, 0.35 * len(lipid_top))))
    sns.scatterplot(
        data=lipid_top,
        x="delta_score",
        y="pair_label",
        size="score_DKD",
        hue="is_lipid_related",
        sizes=(40, 260),
        palette={True: "#d62728", False: "#1f77b4"}
    )
    plt.axvline(0, color="grey", linestyle="--", linewidth=0.8)
    plt.title("Top Upregulated Metabolite Crosstalk Axes (DKD vs Control)")
    plt.xlabel("Communication Score Difference (DKD - Control)")
    plt.ylabel("")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "02_top_lipid_crosstalk_dotplot.pdf"), dpi=300)
    plt.close()

print(">>> Figure 3 MEBOCOST 差异对比可视化完成！")
