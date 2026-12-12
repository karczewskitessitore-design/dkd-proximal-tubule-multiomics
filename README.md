# Multi-omics associations of proximal tubular lipid remodeling, senescence-related expression and fibrotic niches in diabetic kidney disease

Supporting material for the manuscript. The [table index](manuscript/tables/index.csv) lists the caption, filename and notes for the two main tables and thirteen supplementary tables. The CSVs preserve the text, units and precision printed in the manuscript. Tables with additional precision appear in the analysis directories.

## Figures and results

| Manuscript material | Files |
| --- | --- |
| Figure 1. Within-donor comparison of healthy and injured proximal tubule (PT) states | [Figure 1 PDF](audit_20261209/figures/Audit_Figure1_donor_scores.pdf), [PNG](audit_20261209/figures/Audit_Figure1_donor_scores.png), [donor means](audit_20261209/tables/discovery_donor_mean_scores.csv), [all 17 paired tests](audit_20261209/tables/discovery_donor_paired_tests.csv) |
| Figure 2. External single-gene discrimination with direction fixed in GSE96804 | [Figure 2 PDF](audit_20261209/figures/Audit_Figure2_ROC.pdf), [PNG](audit_20261209/figures/Audit_Figure2_ROC.png), [AUCs and bootstrap intervals](audit_20261209/tables/ROC_training_locked_direction.csv) |
| Spatial neighborhoods and block sensitivity | [Participant-level test summaries](audit_20261209/tables/spatial_niche_participant_sensitivity.csv), [block-size and annotation checks](verification/spatial/spatial_block_summary.csv), [leave-one-gene-out correlations](verification/spatial/spatial_leave_one_out_summary.csv) |
| Bulk gene selection and external ridge scores | [Reconstructed feature membership](verification/bulk/feature_reconstruction.csv), [training parameters](verification/bulk/ridge_training_parameters.csv), [training-locked external AUCs](verification/bulk/ridge_locked_external_auc.csv), [historical scoring results](results/revision/bulk_multigene_locked_roc.csv) |
| Clinical expression associations | [Spearman correlations by subgroup](audit_20261209/tables/clinical_recheck_22genes.csv), [gene availability](audit_20261209/tables/clinical_target_gene_availability.csv), [report-level verification summary](verification/bulk/nephroseq_archive_summary.csv) |
| Trajectory replay and RNA library overlap | [Trajectory check](verification/trajectory_and_RNA/dkd_deep_slingshot_replay.csv), [barcode overlap counts](verification/trajectory_and_RNA/discovery_external_overlap.json), [paired state scores](verification/trajectory_and_RNA/external_paired_state_scores.csv) |
| Predicted metabolite–sensor communication | [Group-specific scores and false discovery rates](results/mebocost/mebocost_diff_DKD_vs_Control.csv). To recover the manuscript counts, select the HMDB super-class “Lipids and lipid-like molecules” and count rows with a within-group FDR below 0.05 separately for DKD and controls. |
| Accessibility, regulon estimates and compound docking | [Accessibility summary](results/regulon_drug/gse195460_snatac_gene_accessibility_DN_vs_Control.csv), [regulon estimates](results/regulon_drug/gse195460_tf_regulon_activities.csv), [44 scored poses](results/regulon_drug/vina_docking_summary.csv), [native-ligand redocking](results/revision/vina_redocking_rmsd.csv) |

## Reproducing the analyses

The [run guide](verification/RUNNING.md) documents the numbered workflow scripts, software and data layout. The [figure script](verification/render_manuscript_figures.py) uses the included donor means, paired tests and direction-locked AUC table. From a clone of this repository, the figures can be rendered without downloading expression matrices. Run the following command from the repository root with pandas and matplotlib installed.

    python verification/render_manuscript_figures.py --output-dir rendered_figures

The verification directories contain the outputs of later checks. For the ridge model in Table S9, use the training-locked results for the analysis with fixed training means, standard deviations, coefficients and orientation. Its external AUCs are 0.487 for glomeruli and 0.750 for tubulointerstitium. The historical scoring procedure yields 0.479 and 0.658. Six RNA libraries occur in both GSE131882 and GSE195460. The 53 spatial sections represent 52 participants. These overlaps affect the interpretation of external comparisons.

## Source data

| Resource | Manuscript inputs and access |
| --- | --- |
| NCBI GEO, discovery and external single-nucleus assays | [GSE131882](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131882) and [GSE195460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195460) |
| NCBI GEO, bulk expression and clinical matching | [GSE96804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96804), [GSE30528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30528), [GSE30529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30529) and [GSE104954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104954) |
| KPMP spatial data | [53 source files and download links](data/spatial/KPMP_Visium/KPMP_Visium_DKD_samples.csv), [KPMP Atlas Repository](https://atlas.kpmp.org/repository/), [biopsy descriptor workbook](https://atlas.kpmp.org/api/v1/file/download/a7eb92af-678b-413e-8f06-2948af1a2f10/06f24766-f09c-4dea-a858-53b14965a562_KPMP%20TIV%20Descriptor%20Scores%2010.12.2026.xlsx). [GSE183456](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183456) provides metadata for selected specimens. |
| Nephroseq Research Edition | The published files contain aggregate analyses. Obtain the Ju CKD and Schmid Diabetes TubInt clinical data through [Nephroseq](https://www.nephroseq.org/) under the applicable [access terms](https://nephroseq.org/content/registration/Nephroseq_EULA.pdf). |
| Molecular structures | RCSB Protein Data Bank entries [6N2W](https://www.rcsb.org/structure/6N2W), [5IKR](https://www.rcsb.org/structure/5IKR), [7F3X](https://www.rcsb.org/structure/7F3X) and [2PRG](https://www.rcsb.org/structure/2PRG). Compound identifiers appear in the [ligand table](results/regulon_drug/selected_docking_ligands.csv). |

Original databases and annotations retain their providers’ access and citation conditions. Historical steps that read author-side processed objects or licensed exports require those inputs. The repository includes analysis outputs and provenance so readers can inspect the reported results independently of those steps.
