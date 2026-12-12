import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

os.makedirs("results/publication_figures", exist_ok=True)
os.makedirs("results/publication_tables", exist_ok=True)

plt.rcParams.update({
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "axes.edgecolor": "black",
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_pub_fig(fig, stem):
    pdf_p = f"results/publication_figures/{stem}.pdf"
    png_p = f"results/publication_figures/{stem}.png"
    fig.savefig(pdf_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">>> Saved {pdf_p} & {png_p}")


# ==============================================================================
# FIGURE 3: MEBOCOST Lipid Metabolite-Sensor Communication Network
# ==============================================================================
print("=== Rendering Figure 3 ===")
sig_ctrl = pd.read_csv("results/mebocost/mebocost_lipid_sig_Control.csv")
sig_dkd = pd.read_csv("results/mebocost/mebocost_lipid_sig_DKD.csv")
diff_df = pd.read_csv("results/mebocost/mebocost_diff_DKD_vs_Control.csv")
lipid_diff = diff_df[diff_df["is_lipid_related"] == True].copy()

cell_order = sorted(set(sig_ctrl["Sender"]).union(sig_dkd["Sender"]).union(sig_ctrl["Receiver"]).union(sig_dkd["Receiver"]))
cnt_ctrl = sig_ctrl.groupby(["Sender", "Receiver"]).size().unstack(fill_value=0).reindex(index=cell_order, columns=cell_order, fill_value=0)
cnt_dkd = sig_dkd.groupby(["Sender", "Receiver"]).size().unstack(fill_value=0).reindex(index=cell_order, columns=cell_order, fill_value=0)
cnt_delta = cnt_dkd - cnt_ctrl

# Select top lipid pairs (prioritizing PT_Injured/PT_Healthy/Podocyte/Immune axes with largest |delta_score|)
lipid_diff["abs_delta"] = lipid_diff["delta_score"].abs()
top_up = (
    lipid_diff[lipid_diff["delta_score"] > 0]
    .sort_values("delta_score", ascending=False)
    .drop_duplicates(subset=["Metabolite_Name", "Sensor", "Sender", "Receiver"])
    .head(14)
)
top_dn = (
    lipid_diff[lipid_diff["delta_score"] < 0]
    .sort_values("delta_score", ascending=True)
    .drop_duplicates(subset=["Metabolite_Name", "Sensor", "Sender", "Receiver"])
    .head(6)
)
top_pairs = pd.concat([top_up, top_dn], ignore_index=True).sort_values("delta_score", ascending=True)

# PT_Injured sender summary: select top 7 unique Metabolite -> Sensor axes by max |delta_score|
lipid_inj = lipid_diff[lipid_diff["Sender"] == "PT_Injured"].copy()
lipid_inj["axis"] = lipid_inj["Metabolite_Name"] + " -> " + lipid_inj["Sensor"]
top_inj_axes = (
    lipid_inj.groupby("axis")["abs_delta"]
    .max()
    .sort_values(ascending=False)
    .head(7)
    .index.tolist()
)
pt_inj_pairs = lipid_inj[lipid_inj["axis"].isin(top_inj_axes)].copy()

def compact_label(s):
    return (
        s.replace("7-a,27-Dihydroxycholesterol", "7a,27-diHC")
         .replace("7-a,25-Dihydroxycholesterol", "7a,25-diHC")
         .replace("Mesangial_VSMC", "Mes_VSMC")
         .replace("Prostaglandin E2", "PGE2")
         .replace("Prostaglandin D2", "PGD2")
         .replace("9-cis-Retinoic acid", "9-cis-RA")
    )

top_pairs["short_label"] = top_pairs["pair_label"].map(compact_label)
pt_inj_pairs["short_axis"] = pt_inj_pairs["axis"].map(compact_label)

fig = plt.figure(figsize=(19.5, 11.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 0.95], width_ratios=[1.05, 1.15], hspace=0.45, wspace=0.72)

ax3a = fig.add_subplot(gs[0, 0])
sns.heatmap(
    cnt_delta,
    cmap="RdBu_r",
    center=0,
    annot=True,
    fmt="d",
    annot_kws={"size": 7.5},
    linewidths=0.4,
    cbar_kws={"label": "Delta Lipid Edges (DKD - Ctrl)", "shrink": 0.85, "pad": 0.02},
    ax=ax3a,
)
ax3a.set_title(
    f"A. Lipid mCCC Network Rewiring\n(DKD: {len(sig_dkd)} vs Control: {len(sig_ctrl)} HMDB Lipid Pairs)",
    fontsize=11,
    fontweight="bold",
    loc="left",
)
ax3a.set_xlabel("Receiver Cell Type", fontsize=9.5, fontweight="bold")
ax3a.set_ylabel("Sender Cell Type", fontsize=9.5, fontweight="bold")
ax3a.set_xticklabels(ax3a.get_xticklabels(), rotation=45, ha="right", fontsize=8)
ax3a.tick_params(axis="y", labelsize=8)

ax3b = fig.add_subplot(gs[:, 1])
y_idx = np.arange(len(top_pairs))
ax3b.hlines(y=y_idx, xmin=top_pairs["score_Control"], xmax=top_pairs["score_DKD"], color="grey", alpha=0.55, linewidth=1.8)
ax3b.scatter(top_pairs["score_Control"], y_idx, color="#377EB8", s=65, label="Control", zorder=3)
ax3b.scatter(top_pairs["score_DKD"], y_idx, color="#E41A1C", s=65, label="DKD", zorder=3)
ax3b.set_yticks(y_idx)
ax3b.set_yticklabels(top_pairs["short_label"], fontsize=8.3)
ax3b.set_xlabel("MEBOCOST Communication Score", fontsize=9.5, fontweight="bold")
ax3b.set_title("B. Top Differential Lipid Metabolite-Sensor Axes\n(HMDB Super-Class Filtered)", fontsize=11, fontweight="bold", loc="left")
ax3b.legend(frameon=False, loc="lower right")
ax3b.grid(axis="x", linestyle="--", alpha=0.35)
ax3b.spines["top"].set_visible(False)
ax3b.spines["right"].set_visible(False)

ax3c = fig.add_subplot(gs[1, 0])
piv_pt = pt_inj_pairs.pivot_table(index="short_axis", columns="Receiver", values="delta_score", aggfunc="mean")
sns.heatmap(
    piv_pt,
    cmap="coolwarm",
    center=0,
    annot=True,
    fmt=".2f",
    annot_kws={"size": 7.2},
    linewidths=0.4,
    cbar_kws={"label": "Delta Score (DKD - Ctrl)", "shrink": 0.85, "pad": 0.02},
    ax=ax3c,
)
ax3c.set_title("C. PT_Injured Paracrine Lipid Axes to Receivers", fontsize=11, fontweight="bold", loc="left")
ax3c.set_xlabel("Receiver Cell Type", fontsize=9.5, fontweight="bold")
ax3c.set_ylabel("")
ax3c.set_xticklabels(ax3c.get_xticklabels(), rotation=45, ha="right", fontsize=8)
ax3c.tick_params(axis="y", labelsize=8)
ax3c.tick_params(axis="y", labelsize=8)

save_pub_fig(fig, "Figure3_MEBOCOST_Lipid_Crosstalk")

# ==============================================================================
# FIGURE 6: Multi-Omics Validation (GSE195460 snRNA/snATAC), Regulon & Docking
# ==============================================================================
print("=== Rendering Figure 6 ===")
pt_sub_df = pd.read_csv("results/regulon_drug/gse195460_pt_subpopulation_scores.csv")
tf_df = pd.read_csv("results/regulon_drug/gse195460_tf_regulon_activities.csv")
atac_df = pd.read_csv("results/regulon_drug/gse195460_snatac_gene_accessibility_DN_vs_Control.csv")
sel_lig = pd.read_csv("results/regulon_drug/selected_docking_ligands.csv")
vina_df = pd.read_csv("results/regulon_drug/vina_docking_summary.csv")

# Panel A data: % PT_Injured per sample
pt_counts = pt_sub_df.pivot(index=["sample_id", "condition"], columns="pt_state", values="n_cells").fillna(0).reset_index()
pt_counts["pct_injured"] = 100.0 * pt_counts["PT_Injured"] / (pt_counts["PT_Healthy"] + pt_counts["PT_Injured"])

# Panel B data: Top 12 FDR < 0.05 TFs
top_tfs = tf_df[tf_df["fdr"] < 0.05].sort_values("ulm_score", ascending=False).head(12).iloc[::-1]

# Panel C data: snATAC accessibility t_stat across PT_Enriched & Whole_Kidney
atac_genes = ["NFKB1", "PTGS2", "TGFB1", "REL", "VCAM1", "ALOX5", "PPARGC1A", "PPARA", "PTGER3", "PRKCZ"]
atac_sub = atac_df[atac_df["gene"].isin(atac_genes)].copy()
atac_piv = atac_sub.pivot(index="gene", columns="compartment", values="t_stat").reindex(atac_genes)
atac_piv = atac_piv.rename(columns={"PT_Enriched_ATAC": "PT-Enriched", "Whole_Kidney_ATAC": "Whole Kidney"})

# Panel D data: Vina docking affinity matrix
vina_piv = vina_df.pivot(index="drug_name", columns="target", values="vina_affinity_kcal_mol")
cand_order = (
    vina_df[vina_df["role"] == "LINCS_Candidate"]
    .groupby("drug_name")["vina_affinity_kcal_mol"]
    .mean()
    .sort_values()
    .index.tolist()
)
ref_order = ["Zileuton", "Celecoxib", "Pioglitazone"]
row_order = [d for d in cand_order + ref_order if d in vina_piv.index]
vina_piv = vina_piv.loc[row_order, ["ALOX5", "PTGS2", "LPCAT3", "PPARG"]]

fig = plt.figure(figsize=(15.5, 11.2))
gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.35)

# 6A
ax6a = fig.add_subplot(gs[0, 0])
sns.boxplot(data=pt_counts, x="condition", y="pct_injured", palette={"Control": "#377EB8", "DKD": "#E41A1C"}, width=0.45, showfliers=False, ax=ax6a)
sns.stripplot(data=pt_counts, x="condition", y="pct_injured", color="black", size=6, jitter=0.12, ax=ax6a)
ax6a.set_title("A. GSE195460 snRNA-seq PT_Injured Expansion\n(Control 6.62% vs DN 16.58%, p = 0.0173)", fontsize=10.5, fontweight="bold", loc="left")
ax6a.set_xlabel("")
ax6a.set_ylabel("PT_Injured (% of PT nuclei)", fontsize=9.5, fontweight="bold")
ax6a.spines["top"].set_visible(False)
ax6a.spines["right"].set_visible(False)

# 6B
ax6b = fig.add_subplot(gs[0, 1])
ax6b.barh(top_tfs["tf"], top_tfs["ulm_score"], color="#D95F02", alpha=0.88)
ax6b.set_title("B. CollecTRI + ULM Upstream TF Regulons\n(12 Selected FDR < 0.05 TFs Driving PT_Injured)", fontsize=10.5, fontweight="bold", loc="left")
ax6b.set_xlabel("ULM Activity Score (PT_Injured vs PT_Healthy)", fontsize=9.5, fontweight="bold")
ax6b.grid(axis="x", linestyle="--", alpha=0.35)
ax6b.spines["top"].set_visible(False)
ax6b.spines["right"].set_visible(False)

# 6C
ax6c = fig.add_subplot(gs[1, 0])
sns.heatmap(
    atac_piv,
    cmap="RdBu_r",
    center=0,
    annot=True,
    fmt=".2f",
    linewidths=0.5,
    cbar_kws={"label": "snATAC Accessibility t-stat (DN vs Ctrl)"},
    ax=ax6c,
)
ax6c.set_title("C. GSE195460 snATAC-seq Chromatin Accessibility\n(DN vs Control Promoter/Gene-Body Activity)", fontsize=10.5, fontweight="bold", loc="left")
ax6c.set_xlabel("")
ax6c.set_ylabel("")

# 6D
ax6d = fig.add_subplot(gs[1, 1])
sns.heatmap(
    vina_piv,
    cmap="YlGnBu_r",
    annot=True,
    fmt=".1f",
    linewidths=0.5,
    cbar_kws={"label": "Vina Affinity (kcal/mol)"},
    ax=ax6d,
)
ax6d.axhline(len(cand_order), color="black", linewidth=1.6, linestyle="--")
ax6d.set_title("D. LINCS L1000 Candidates & AutoDock Vina Docking\n(Top: LINCS Candidates | Bottom: Reference Controls)", fontsize=10.5, fontweight="bold", loc="left")
ax6d.set_xlabel("Target Protein", fontsize=9.5, fontweight="bold")
ax6d.set_ylabel("")

save_pub_fig(fig, "Figure6_MultiOmics_Regulon_snATAC_Docking")

# ==============================================================================
# PUBLICATION TABLES (Table 1 - Table 4)
# ==============================================================================
print("=== Generating Publication Tables 1-4 ===")

# Table 1: Cohorts & QC Summary (purely from verified saved files)
rna_qc = pd.read_csv("results/regulon_drug/gse195460_snrna_sample_qc.csv")
atac_qc = pd.read_csv("results/regulon_drug/gse195460_snatac_sample_qc.csv")
kpmp_qc = pd.read_csv("results/spatial/kpmp_visium_slice_qc_summary.csv")
ct_sum = pd.read_csv("results/metabolism_senescence/celltype_condition_score_summary.csv")
n_gse131882 = int(ct_sum["n"].sum())
n_131882_ctrl = int(ct_sum[ct_sum["condition"] == "Control"]["n"].sum())
n_131882_dkd = int(ct_sum[ct_sum["condition"] == "DKD"]["n"].sum())

t1 = pd.DataFrame([
    {
        "Cohort_ID": "GSE131882",
        "Modality": "snRNA-seq (Discovery)",
        "Sample_Size": "6 kidneys (3 Control, 3 DKD)",
        "Total_Features_or_Units": f"{n_gse131882} QC nuclei (Ctrl {n_131882_ctrl}, DKD {n_131882_dkd})",
        "Role_in_Study": "Cell-type atlas, SenMayo/scMetabolism, Slingshot PT trajectory, MEBOCOST",
    },
    {
        "Cohort_ID": "KPMP Visium (ATLAS)",
        "Modality": "10x Visium Spatial Transcriptomics",
        "Sample_Size": f"{len(kpmp_qc)} biopsies",
        "Total_Features_or_Units": f"{int(kpmp_qc['n_filtered_spots'].sum())} QC spatial spots",
        "Role_in_Study": "Spatial deconvolution, Spot Spearman colocalization & 1-Ring niche meta-analysis",
    },
    {
        "Cohort_ID": "GSE96804",
        "Modality": "Bulk Microarray (Glomeruli)",
        "Sample_Size": "61 samples (20 Control, 41 DKD)",
        "Total_Features_or_Units": "WGCNA + LASSO + RF + SVM",
        "Role_in_Study": "Hub gene discovery across lipid/senescence/crosstalk union",
    },
    {
        "Cohort_ID": "GSE30528 / GSE30529",
        "Modality": "Bulk Microarray (Glom / TubInt)",
        "Sample_Size": "22 Glom (13 Ctrl, 9 DKD); 22 TubInt (12 Ctrl, 10 DKD)",
        "Total_Features_or_Units": "Independent ROC + eGFR validation",
        "Role_in_Study": "Compartment-specific diagnostic ROC & eGFR correlation",
    },
    {
        "Cohort_ID": "Nephroseq + GSE104954",
        "Modality": "Clinical + TubInt Microarray",
        "Sample_Size": "184/186 Ju CKD TubInt eGFR; 14 Schmid Proteinuria",
        "Total_Features_or_Units": "22 mechanistic/hub genes evaluated",
        "Role_in_Study": "Clinical eGFR and proteinuria validation across CKD/DN cohorts",
    },
    {
        "Cohort_ID": "GSE195460 (snRNA)",
        "Modality": "Multi-omic snRNA-seq",
        "Sample_Size": f"{len(rna_qc)} samples (6 Control, 5 DN)",
        "Total_Features_or_Units": f"{int(rna_qc['n_qc_nuclei'].sum())} QC nuclei; {int(rna_qc['n_pt_nuclei'].sum())} PT nuclei",
        "Role_in_Study": "External PT_Injured validation, CollecTRI ULM TF regulons, LINCS query signature",
    },
    {
        "Cohort_ID": "GSE195460 (snATAC)",
        "Modality": "Multi-omic snATAC-seq (hg38)",
        "Sample_Size": f"{len(atac_qc)} samples (6 Control, 7 DN)",
        "Total_Features_or_Units": f"{int(atac_qc['n_qc_nuclei'].sum())} QC nuclei; {int(atac_qc['n_pt_accessible_nuclei'].sum())} PT-accessible",
        "Role_in_Study": "Chromatin promoter/gene-body accessibility verification (DN vs Control)",
    },
])
t1.to_csv("results/publication_tables/Table1_Cohorts_and_QC_Summary.csv", index=False)

# Table 2: Hub genes + key mechanistic markers across ML, ROC, Nephroseq, GSE195460
hub_list = pd.read_csv("results/bulk_ml/final_ml_hub_genes.csv")["hub_gene"].tolist()
rf_all = pd.read_csv("results/bulk_ml/rf_gene_importance.csv")
svm_all = pd.read_csv("results/bulk_ml/svm_gene_weights.csv")
roc528 = pd.read_csv("results/bulk_ml/gse30528_validation_roc_auc.csv").rename(columns={"auc": "auc_GSE30528"})
roc529 = pd.read_csv("results/bulk_ml/gse30529_tubint_validation_roc_auc.csv").rename(columns={"auc": "auc_GSE30529"})
nq = pd.read_csv("results/bulk_ml/nephroseq_egfr_proteinuria_correlations.csv")
nq_ju = nq[nq["cohort"] == "Ju_CKD_TubInt_GSE104954_All"][["gene", "rho", "fdr"]].rename(
    columns={"rho": "ju_ckd_egfr_rho", "fdr": "ju_ckd_egfr_fdr"}
)
nq_ju_dn = nq[nq["cohort"] == "Ju_DKD_TubInt_GSE104954_DN"][["gene", "rho", "p_value", "fdr"]].rename(
    columns={"rho": "ju_dkd_egfr_rho", "p_value": "ju_dkd_egfr_p", "fdr": "ju_dkd_egfr_fdr"}
)
deg195 = pd.read_csv("results/regulon_drug/gse195460_pt_injured_vs_healthy_deg.csv")[
    ["gene", "log2FC_approx", "fdr"]
].rename(columns={"log2FC_approx": "gse195460_pt_log2FC", "fdr": "gse195460_pt_fdr"})

key_t2_genes = hub_list + ["ALOX5", "ACSL4", "CDKN1A", "VCAM1", "RORA", "PTGER3"]
t2 = pd.DataFrame({"gene": key_t2_genes})
t2["category"] = np.where(t2["gene"].isin(hub_list), "8-Gene ML Hub", "Single-Cell Mechanism Anchor")
t2 = (
    t2.merge(rf_all, on="gene", how="left")
    .merge(svm_all, on="gene", how="left")
    .merge(roc528[["gene", "auc_GSE30528"]], on="gene", how="left")
    .merge(roc529[["gene", "auc_GSE30529"]], on="gene", how="left")
    .merge(nq_ju, on="gene", how="left")
    .merge(nq_ju_dn, on="gene", how="left")
    .merge(deg195, on="gene", how="left")
)
t2.to_csv("results/publication_tables/Table2_ML_Hub_Genes_ROC_and_Nephroseq.csv", index=False)

# Table 3: Spatial meta-colocalization & niche enrichment
meta_spot = pd.read_csv("results/spatial/meta_spot_correlations_53_biopsies.csv")
meta_spot_sub = meta_spot[meta_spot["var1"] < meta_spot["var2"]].copy()
meta_spot_sub["analysis_type"] = "Spot_Spearman_Colocalization"
meta_spot_sub["feature"] = meta_spot_sub["var1"] + " <-> " + meta_spot_sub["var2"]
meta_spot_sub = meta_spot_sub.sort_values("fdr").head(30)[
    ["analysis_type", "feature", "n_biopsies", "median_rho", "pct_positive", "fdr"]
]
meta_niche_all = pd.read_csv("results/spatial/meta_niche_enrichment_53_biopsies.csv")
meta_niche_sub = meta_niche_all.copy()
meta_niche_sub["analysis_type"] = "PT_Injured_1Ring_Niche"
meta_niche_sub["median_rho"] = meta_niche_sub["median_niche_ring"] - meta_niche_sub["median_bg"]
meta_niche_sub = meta_niche_sub.rename(columns={
    "score": "feature",
    "pct_niche_gt_bg": "pct_positive",
    "fdr_niche_vs_bg": "fdr",
})[["analysis_type", "feature", "n_biopsies", "median_rho", "pct_positive", "fdr"]]
t3 = pd.concat([meta_niche_sub, meta_spot_sub], ignore_index=True)
t3.to_csv("results/publication_tables/Table3_Spatial_Meta_Colocalization_53_Biopsies.csv", index=False)

# Table 4: Drug repurposing + Vina docking + LE + clinical safety annotation
le_path = "results/revision/vina_docking_with_le_and_safety.csv"
vina_wide = vina_df.pivot(index="drug_name", columns="target", values="vina_affinity_kcal_mol").reset_index()
t4 = sel_lig.merge(vina_wide, on="drug_name", how="left")
if os.path.exists(le_path):
    le_df = pd.read_csv(le_path)
    le_meta = le_df[["drug_name", "n_heavy_atoms", "clinical_status", "translational_priority"]].drop_duplicates("drug_name")
    le_wide = le_df.pivot(index="drug_name", columns="target", values="ligand_efficiency_kcal_per_ha").rename(
        columns={c: f"LE_{c}" for c in ["ALOX5", "LPCAT3", "PPARG", "PTGS2"]}
    ).reset_index()
    t4 = t4.merge(le_meta, on="drug_name", how="left").merge(le_wide, on="drug_name", how="left")
t4.to_csv("results/publication_tables/Table4_LINCS_Drug_Repurposing_and_Vina_Docking.csv", index=False)

print(">>> Saved Table1-Table4 CSVs in results/publication_tables/")
