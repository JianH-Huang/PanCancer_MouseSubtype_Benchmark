# Upstream scripts

These scripts made the input files used by `six_cancer_pipeline/`. They are copies of the project scripts, included so that each input can be traced. The HCC readers in this release use its canonical label snapshot, in-house manifest and scoped sample scores. Public reference livers are identified by their study and sample identifiers.

They need public TCGA and GEO data that are not included here. Most find their inputs from their original place in the project, so they will not run from this folder without changes to the paths. To check the HCC, CRC, BRCA and PAAD panels without changing any files, use `six_cancer_pipeline/verify_panel_rebuild.R`.

| Script | Main outputs used later |
|---|---|
| `run_gene_order.R` (run once each for `HCC`, `CRC`, `BRCA` and `PAAD`) | `*_learned_gene_pairs.csv`, held-out scores and performance, mouse sample scores, group medians, and the MMTV-PyMT scores for GSE76772 |
| `audit_hcc_holdout.R` | `HCC_holdout_pairwise_diagnostics.csv` |
| `audit_mouse_negative_controls.R` | `mouse_tissue_control_scores.csv` |
| `audit_gene_order_input_units.R` | `input_unit_audit/sample_scores.csv` |
| `hcc_study_controls_analyse.R` (originally `analyse.R`) | `groups.csv`, `pairs_ic2.csv`, `repeated.csv` and the GSE174074 contrasts |
| `audit_public_controls.R` | `alb_contrasts.csv` and `den_contrasts.csv` |
| `characterise_human_pathways.R` | `human_iC1_pathway_frequencies.csv`. **Replaced by `run_human_driver_frequencies.R`**, because it also counted patients without mutation data in the denominators. |
| `compare_wnt_programme.R` | `mouse_wnt_by_group.csv` (now recalculated by `apply_hcc_updates.R`) |
| `validate_genotype_interaction.R` | Earlier GSE273806 results. **Replaced by `run_genotype_analysis.R`.** This version merges two p53fl genotypes and does not consider AAV-Cre dose, so its comments and conclusions about *Pten* no longer apply. |
| `validate_crc_tissue_compartments.R`, `validate_crc_external_models.R` | External CRC scores |
| `validate_paad_external_mouse.R`, `score_external_pancreatic.R` (originally `score_external.R`) | External PAAD scores |
| `validate_brca_model_phenotypes.R`, `validate_brca_stat1_array.R` | External BRCA scores |
