# Reproducing the DKD analyses

## Check the released data

From the clone root, run the following command with Python 3. It uses the two released GSE195460 tables under `results/regulon_drug/` and the Python standard library. Compare the six rows in `rerun/rna/external_paired_state_scores.csv` with `verification/trajectory_and_RNA/external_paired_state_scores.csv`. They give the paired effects and multiple-testing adjustments for three scores in the full and nonshared sample sets.

```sh
python run_stage.py verification/trajectory_and_RNA/dkd_state_score_check.py rerun/rna
```

## Set the working directory

All commands below start in the clone root. By default, the stages read and write under that directory. To use a separate, writable project tree, set `DKD_PROJECT_ROOT` to its absolute path. Put the required `data/`, `results/`, and `audit_20261209/` inputs inside it, keeping the directory names shown below. Copy any required released tables or manifest into the matching locations there. Stage arguments containing relative paths resolve inside the working tree. Historical analysis stages write files under their original names, so use a separate working tree when retaining an earlier run for comparison.

The launcher runs Python stages with the active interpreter. For R, use `Rscript` on the search path or set `DKD_RSCRIPT` to its executable. Set `DKD_RLIB` when an analysis package is installed in an additional R library. On PowerShell, for example, set `$env:DKD_PROJECT_ROOT = (Resolve-Path '../dkd-work').Path` after creating that directory.

## Historical analysis stages

| Stage | Inputs and operation |
| --- | --- |
| Discovery and trajectory | Set `DKD_COHORTS=GSE131882` to select the manuscript's six discovery donors. Run `01_fetch_and_qc.R`, `02_scMetabolism_SenMayo.R`, then `02b_pt_annotation_and_monocle3.R`. The first stage obtains GEO supplements. Scoring uses `data/genesets/SAUL_SEN_MAYO.gmt`. The trajectory method depends on installed packages. The separate Slingshot replay checks the archived fit. |
| Cell communication | `03_run_mebocost.py` reads the expression matrix, genes, barcodes and metadata from `data/for_mebocost/`. Set `MEBOCOST_CONF` to the installed database configuration. For `03b_mebocost_diff_plots.py`, set `MEBOCOST_HMDB_TSV` to the matching HMDB annotation file. `03c_cellchat_nichenet.R` is an optional communication analysis. |
| Spatial transcriptomics | Obtain the 53 archives listed in `data/spatial/KPMP_Visium/KPMP_Visium_DKD_samples.csv`. Each section needs a folder named for its `sample_id` with its filtered 10x H5 matrix and the accompanying `spatial/` files. With the discovery reference and gene set in place, run `04_spatial_colocalization.R`. |
| Bulk expression | `05_bulk_ml_clinical.R` uses GEO series matrices and caches cleaned cohort objects in `data/bulk/`. For clinical associations, `05b_nephroseq_clinical_analysis.R` also requires the locally obtained Nephroseq clinical table. The feature-selection stage contains fallback rules. The separate locked analysis documents the post hoc reconstruction. |
| External multiomics | Put the GEO GSE195460 matrices in `data/multiomics/GSE195460/`. Keep filenames ending in `filtered_feature_bc_matrix.h5` for RNA and `filtered_peak_bc_matrix.h5` for ATAC. Run `06_gse195460_snrna_validation_and_tf.py`, then `06b_gse195460_snatac_accessibility.py`. The ATAC stage also uses the UCSC hg38 RefSeq annotation in `data/genesets/ucsc_refseq_genes.txt.gz`. |
| Signature and docking analyses | `06_regulon_and_cmap.R` is an ancillary workflow. The external RNA and consensus signatures feed `06c_lincs_drug_repurposing.py`; run `06d_run_autodock_vina.py` for the study docking screen and `08b_revision_docking_redock_and_le.py` for the docking checks. Configure Vina and Meeko's receptor-preparation executable through `DKD_VINA` and `DKD_MK_RECEPTOR` or put them on the executable search path. The scripts use public Enrichr, structure, and compound resources. |
| Earlier figures and additional analyses | `08a_revision_stats_and_pseudobulk.R` uses stored Seurat objects, a scored spatial section and cleaned bulk objects. `07a_render_pub_figures_R.R` and `07b_render_pub_figures_Py.py` read prior stage outputs to draw historical figures and produce tables. For the revised claims, refer to the manuscript and verification tables. |

Run each stage as `python run_stage.py SCRIPT`. In PowerShell, use `$env:DKD_COHORTS = 'GSE131882'`; in a POSIX shell, use `export DKD_COHORTS=GSE131882`. The discovery script's default also selects GSE195460, which the manuscript analyzes separately.

`00_cloud_env_setup.sh` documents the historical Ubuntu environment bootstrap, including Seurat, Harmony, scMetabolism and MEBOCOST. Individual stages also require their imported libraries. These include GEOquery, AnnotationDbi, org.Hs.eg.db and Biobase for expression processing, WGCNA, glmnet, randomForest, e1071 and pROC for feature selection, and Slingshot for the trajectory replay. Python stages use pandas, NumPy, SciPy, h5py, Scanpy, decoupler with its `op` and `mt` APIs, matplotlib, seaborn, scikit-learn, statsmodels and requests as applicable. Docking also uses RDKit and Meeko. Package versions documented for the post hoc bulk check are R 4.6.2, glmnet 5.2 and Matrix 1.7-6. The bootstrap covers a subset of these stages.

## Recheck the clinical and bulk results

The original audit uses four cleaned cohort objects (`GSE96804`, `GSE30528`, `GSE30529`, `GSE104954`), the final candidate list and the local Nephroseq clinical table. The commands below write cohort-level expression extracts and the clinical sample crosswalk into the local working tree. The report check also needs the original authorized reports archive at `data/bulk(1).zip`, containing `bulk/nephroseq_clinical.csv` and the indexed CSV reports in `bulk/nephroseq_figure5_raw/`.

```sh
python run_stage.py audit_20261209/export_bulk.R
python run_stage.py audit_20261209/audit_bulk.py
python run_stage.py verification/bulk/nephroseq_report_checks.R rerun/clinical
python run_stage.py verification/bulk/locked_bulk_checks.R rerun/bulk
python run_stage.py verification/bulk/compare_lasso_pdf.py rerun/bulk
```

The locked bulk check can run independently of Nephroseq. It reads the three training/validation RDS objects, the archived feature rankings, and inputs referenced in the candidate-list function in `05_bulk_ml_clinical.R`. The final command also needs the original `results/bulk_ml/01_lasso_cv_curve.pdf` and checks the PDF drawing stream against the reconstruction. The frozen coefficients, folds, score directions and external results belong to the post hoc run.

## Recheck the trajectory

With `data/processed/dkd_pt_trajectory.rds` and `results/trajectory/pt_pseudotime_score_correlations.csv` present, run the commands below. The first rechecks the recorded rank correlations. The second replays Slingshot on the stored UMAP and cell-state labels. The recorded replay used Slingshot 2.20.0 and R 4.6.2.

```sh
python run_stage.py verification/trajectory_and_RNA/dkd_traj_deep.R rerun/trajectory
python run_stage.py verification/trajectory_and_RNA/dkd_replay_sling.R rerun/trajectory
```

## Obtain KPMP metadata and repeat the spatial checks

The archived file-ID filter is in `verification/spatial/public_repository_query.json`. The first command below submits it to the official Atlas Repository search endpoint. It validates that each of the 53 file IDs occurs exactly once and writes the six fields needed for the provenance checks into `rerun/spatial/public_repository_records.csv`. The two audit stages obtain GEO series metadata and adjudicated participant diagnoses. The latter uses the participant IDs in the local Visium manifest. [KPMP Atlas Repository](https://atlas.kpmp.org/repository/) · [GEO GSE183456](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183456)

```sh
python run_stage.py verification/spatial/prepare_kpmp_records.py rerun/spatial
python run_stage.py audit_20261209/fetch_sources.py
python run_stage.py audit_20261209/kpmp_diagnoses.py
```

If the search endpoint requires access through the Atlas interface, use the official repository session to obtain the matching file search results. For one saved JSON search response covering all IDs, pass `--response /path/to/official-response.json` after the output directory. Alternatively set `DKD_KPMP_RECORDS_CSV` to a local CSV exported from official records with the columns `file_id`, `file_name`, `package_id`, `redcap_id`, `primary_adjudicated_category` and `sample_type`. The source response and the per-participant clinical and pathology outputs are local inputs and work products.

After obtaining the section matrices, tissue coordinates, original QC summary and SenMayo gene set, run the following checks. The audit of donor means additionally needs the original `data/for_mebocost/metadata.csv` and historical spatial and clinical output tables. The block analysis uses NumPy, pandas, h5py, and SciPy with `stats.false_discovery_control`. The optional cache export uses the two archived scored Seurat objects in `data/processed/`. Run it before the spatial script to include the historical label-transfer analysis; the marker-based branch operates directly on the matrices.

```sh
python run_stage.py audit_20261209/audit_stats.py
python run_stage.py verification/spatial/extract_cached.R rerun/spatial
python run_stage.py verification/spatial/run_spatial_sensitivity.py rerun/spatial
```

For the pathology crosswalk, obtain the KPMP TIV descriptor workbook used in the analysis. The recorded SHA-256 is `bcac4354174fb58ab980bea6e243e3ec9565a31583cc4d7b22bc3335b52cc1a9`. Then run `python run_stage.py verification/spatial/match_pathology.py /path/to/workbook.xlsx rerun/spatial` with openpyxl and pandas. It matches specimen descriptors to the participants listed in the preceding spatial provenance output. [KPMP TIV descriptor workbook](https://atlas.kpmp.org/api/v1/file/download/a7eb92af-678b-413e-8f06-2948af1a2f10/06f24766-f09c-4dea-a858-53b14965a562_KPMP%20TIV%20Descriptor%20Scores%2010.12.2026.xlsx)
