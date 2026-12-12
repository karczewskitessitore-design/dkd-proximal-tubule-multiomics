#!/usr/bin/env python3
# ==============================================================================
# 03_run_mebocost.py
# 作用：
#   1) 读取 02_scMetabolism_SenMayo.R 导出的单细胞矩阵与元数据构建 AnnData
#   2) 按疾病组（DKD vs Control）运行 MEBOCOST 推断代谢物介导的细胞间通讯
#   3) 提取“脂肪酸 / 花生四烯酸 / 磷脂”等脂质串扰通讯对，定位 Sender -> Receiver
# 运行：conda activate mebocost && python 03_run_mebocost.py
# ==============================================================================

import os
import pickle
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from mebocost import mebocost

DATA_DIR = "data/for_mebocost"
OUT_DIR = "results/mebocost"
os.makedirs(OUT_DIR, exist_ok=True)


def find_mebocost_config():
    candidates = [
        os.environ.get("MEBOCOST_CONF", ""),
        os.path.expanduser("~/tools/MEBOCOST/mebocost.conf"),
        "mebocost.conf",
    ]
    for path in candidates:
        if path and os.path.exists(path):
            return path
    raise FileNotFoundError(
        "未找到 mebocost.conf，请设置环境变量 MEBOCOST_CONF 为该配置文件的路径。"
    )


MEBOCOST_CONF = find_mebocost_config()
print(f">>> 使用 MEBOCOST 配置文件: {MEBOCOST_CONF}")

def run_mebocost_by_condition(adata_sub, cond_label, group_col="cell_type", threads=1):
    print(f">>> [2/4] 运行 MEBOCOST 代谢物细胞通讯推断: {cond_label} ({adata_sub.n_obs} cells, threads={threads})...")
    mebo_obj = mebocost.create_obj(
        adata=adata_sub,
        group_col=group_col,
        species="human",
        config_path=MEBOCOST_CONF,
        thread=threads
    )
    commu_res = mebo_obj.infer_commu(
        n_shuffle=1000,
        seed=12345,
        min_cell_number=20
    )
    out_csv = os.path.join(OUT_DIR, f"mebocost_commu_{cond_label}.csv")
    commu_res.to_csv(out_csv, index=False)

    # 保存对象（pkl）以便后续可视化复用
    mebo_pkl = os.path.join(OUT_DIR, f"mebo_obj_{cond_label}.pk")
    if hasattr(mebocost, "save_obj"):
        mebocost.save_obj(mebo_obj, path=mebo_pkl)
    else:
        with open(mebo_pkl, "wb") as f:
            pickle.dump(mebo_obj, f)
    return mebo_obj, commu_res


def main():
    print(">>> [1/4] 读取 R 导出的归一化矩阵与细胞元数据...")
    mtx = mmread(os.path.join(DATA_DIR, "matrix.mtx")).T.tocsr()
    genes = pd.read_csv(os.path.join(DATA_DIR, "genes.tsv"), header=None, sep="\t")[0].values
    barcodes = pd.read_csv(os.path.join(DATA_DIR, "barcodes.tsv"), header=None, sep="\t")[0].values
    meta = pd.read_csv(os.path.join(DATA_DIR, "metadata.csv"), index_col=0)

    adata = sc.AnnData(X=mtx)
    adata.var_names = genes
    adata.obs_names = barcodes
    adata.obs = meta.loc[adata.obs_names]

    # 确保分组列为字符串类型
    adata.obs["cell_type"] = adata.obs["cell_type"].astype(str)
    adata.obs["condition"] = adata.obs["condition"].astype(str)

    # 保存一份标准 h5ad 方便后续复用
    adata.write_h5ad(os.path.join(DATA_DIR, "dkd_scored.h5ad"))
    print(f"    AnnData 构建完成: {adata.n_obs} cells x {adata.n_vars} genes")

    # Windows 下默认单线程避免 spawn 复制大对象爆内存，Linux 云端默认 8 线程
    threads = int(os.environ.get("MEBOCOST_THREADS", "1" if os.name == "nt" else "8"))

    # 分别推断 DKD 组与 Control 组的代谢物通讯网络，用于病例-对照差异对比
    res_dict = {}
    for cond in ["DKD", "Control"]:
        sub = adata[adata.obs["condition"] == cond].copy()
        if sub.n_obs < 100:
            print(f"    跳过 {cond}（细胞数过少: {sub.n_obs}）")
            continue
        _, commu_df = run_mebocost_by_condition(sub, cond_label=cond, threads=threads)
        res_dict[cond] = commu_df

    # --------------------------------------------------------------------------
    # Step 3: 筛选显著的“脂质/脂肪酸/花生四烯酸”跨细胞串扰对
    # ------------------------------------------------------------------------------
    print(">>> [3/4] 筛选显著脂质代谢物通讯对 (p_val / fdr < 0.05)...")
    lipid_keywords = (
        "acid|lipid|arachidon|palmit|oleate|linole|choline|carnitine|"
        "cholesterol|prostaglandin|leukotriene|ceramide|sphingosine"
    )

    for cond, df in res_dict.items():
        # MEBOCOST 结果表中通常包含 Metabolite_Name, Sender, Receiver, Sensor, Comms_Score, pval / fdr
        pval_col = "fdr" if "fdr" in df.columns else ("permutation_test_fdr" if "permutation_test_fdr" in df.columns else None)
        sig_df = df.copy()
        if pval_col is not None:
            sig_df = sig_df[sig_df[pval_col] < 0.05]

        met_col = "Metabolite_Name" if "Metabolite_Name" in sig_df.columns else "Metabolite"
        if met_col in sig_df.columns:
            lipid_sig = sig_df[sig_df[met_col].astype(str).str.contains(lipid_keywords, case=False, na=False)]
            lipid_out = os.path.join(OUT_DIR, f"mebocost_lipid_sig_{cond}.csv")
            lipid_sig.to_csv(lipid_out, index=False)
            print(f"    [{cond}] 显著脂质通讯对数量: {len(lipid_sig)} -> 已保存至 {lipid_out}")

    print(">>> [4/4] MEBOCOST 推断流程完成！可对比 DKD vs Control 差异脂质串扰网络用于 Figure 3。")


if __name__ == "__main__":
    main()
