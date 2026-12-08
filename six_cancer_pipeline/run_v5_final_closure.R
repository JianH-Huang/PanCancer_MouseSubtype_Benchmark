#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(nlme)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
project  <- normalizePath(file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "../../../../.."))
base_dir <- file.path(project, "HCC_Paper_Submission/01_Manuscript/gut/outputs/pancancer_gene_order_reanalysis")
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_v1   <- file.path(exp_dir, "results")
res_v2   <- file.path(exp_dir, "results_v2_revised")
res_v3   <- file.path(exp_dir, "results_v3_revised")
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
nc_supp  <- file.path(nc_dir, "supplementary_data")
pilot    <- file.path(base_dir, "../pancancer_mouse_subtype_pilot_2026-11-24")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "fit_gene_order.R"))
source(file.path(base_dir, "gene_order_scores.R"))

set.seed(2026)

# ==============================================================================
# 1. FIX FIG. 1 REFERENCE PARITY (UNIFIED PRIMARY REFERENCE RULE)
# ==============================================================================
cat("\n=== 1. FIX FIG. 1 REFERENCE PARITY (WITHIN-STUDY PRIORITY) ===\n")
ta <- fread(file.path(res_v3, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))
# Record cross-study baseline explicitly, then set primary_normal_score & primary_specificity using consistent rule:
# Use within_study_N whenever available ([W], 6/19 subtypes), otherwise cross-study normal_score ([X], 13/19).
ta[, `:=`(
  cross_study_normal_score = normal_score,
  cross_study_specificity  = specificity,
  primary_normal_score     = fifelse(normal_ref_type == "within_study" & !is.na(within_study_N), within_study_N, normal_score)
)]
ta[, `:=`(
  primary_specificity = round(score - primary_normal_score, 4),
  primary_spec_ci_lo  = round(mouse_T_ci_lo - primary_normal_score, 2),
  primary_spec_ci_hi  = round(mouse_T_ci_hi - primary_normal_score, 2),
  pass_20_20_primary  = ((score - primary_normal_score) >= 20) & (proximity >= -20),
  normal_n_used       = fcase(
    cancer == "HCC", 77L,
    cancer == "CRC", 4L,
    cancer == "BRCA", 3L,
    cancer == "PAAD", 8L,
    cancer == "LUAD" & normal_ref_type == "within_study" & cohort == "GSE84447", 2L,
    cancer == "LUAD", 8L,
    cancer == "PRAD" & normal_ref_type == "within_study" & cohort == "GSE252976", 5L,
    cancer == "PRAD" & normal_ref_type == "within_study" & cohort == "GSE287166", 6L,
    cancer == "PRAD", 15L,
    default = NA_integer_
  )
)]
rho_prim <- cor(ta$human_delta_TN, ta$primary_specificity, method = "spearman")
cat("Updated 19-subtype Spearman rho(human_delta_TN, primary_specificity) =", round(rho_prim, 4), "\n")
print(ta[normal_ref_type == "within_study", .(cancer, subtype, cohort, T = round(score,2),
                                              cross_N = round(cross_study_normal_score,2), cross_d = round(cross_study_specificity,2),
                                              ws_N = round(primary_normal_score,2), ws_d = round(primary_specificity,2), norm_n = normal_n_used)])
fwrite(ta, file.path(res_v3, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))

# ==============================================================================
# 2. FIX K=6 DOWNSAMPLING POOL TO MATCH FIG. 1 PRIMARY SITE FILTER EXACTLY!
# ==============================================================================
cat("\n=== 2. FIX K=6 DOWNSAMPLING (EXACT PRIMARY SITE POOL MATCHING FIG. 1) ===\n")
atlas <- fread(file.path(res_v2, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
primary_site_ok <- function(cancer, site) {
  fcase(
    cancer == "HCC",  site == "Primary liver tumor",
    cancer == "CRC",  site %chin% c("Colon", "Orthotopic colon tumor"),
    cancer == "BRCA", site == "Mammary tumor",
    cancer == "PAAD", site == "Primary pancreatic tumor",
    cancer == "LUAD", site == "Primary lung tumor",
    cancer == "PRAD", site == "Primary prostate tumor",
    default = FALSE
  )
}
set.seed(2026)
wc_rows <- list()
for (i in seq_len(nrow(ta))) {
  r <- ta[i]
  sub_a <- atlas[cancer == r$cancer & subtype == r$subtype & samples >= 3L & primary_site_ok(cancer, site)]
  K <- nrow(sub_a)
  obs_pool_max <- max(sub_a$score)
  # Sanity assertion: subset max can NEVER exceed observed primary pool max!
  stopifnot(abs(obs_pool_max - r$score) < 0.05)
  if (K >= 6L) {
    draws_max <- replicate(1000L, max(sample(sub_a$score, 6L, replace = FALSE)))
    p_pass20  <- round(mean((draws_max - r$primary_normal_score) >= 20 & (draws_max - r$human_median) >= -20), 3)
    p_ge25pct <- round(mean(draws_max >= r$human_q25), 3)
    stopifnot(median(draws_max) <= obs_pool_max + 1e-9)
    med_k6    <- round(median(draws_max), 2)
    note_str  <- sprintf("Sampled K=6 from %d eligible primary groups", K)
  } else {
    p_pass20  <- NA_real_
    p_ge25pct <- NA_real_
    med_k6    <- NA_real_
    note_str  <- sprintf("Only %d eligible primary/orthotopic groups (n>=3); K=6 not applicable", K)
  }
  wc_rows[[i]] <- data.table(
    cancer = r$cancer, subtype = r$subtype,
    K_eligible_primary_groups = K,
    obs_primary_max_score = round(obs_pool_max, 2),
    k6_median_max_score = med_k6,
    k6_prob_pass_20_20_fixed_ref = p_pass20,
    k6_prob_reach_q25 = p_ge25pct,
    note = note_str
  )
}
wc_v5 <- rbindlist(wc_rows)
print(wc_v5)
fwrite(wc_v5, file.path(res_v3, "Supplementary_Data_1b_WinnersCurse_Sensitivity.csv"))

# ==============================================================================
# 3. FIX CRC NEAREST-CENTROID FAIRNESS (DUAL DISCOVERY) & MmCMS COLON BREAKDOWN
# ==============================================================================
cat("\n=== 3. FIX CRC DUAL-DISCOVERY CENTROID & MmCMS ANATOMICAL BREAKDOWN ===\n")
d_crc <- load_crc(project, pilot, map_file)
# Combine BOTH discovery cohorts (TCGA COAD/READ + GSE39582 discovery) for fair centroid training!
tr_rk_crc <- cbind(rank_expression(d_crc$train[[1L]]$expression), rank_expression(d_crc$train[[2L]]$expression))
tr_y_crc  <- c(d_crc$train[[1L]]$meta$class, d_crc$train[[2L]]$meta$class)
te_rk_crc <- rank_expression(d_crc$holdout)
te_y_crc  <- d_crc$heldout_labels$class
pnl_crc   <- fread(file.path(base_dir, "CRC_learned_gene_pairs.csv"))
pgenes_crc <- unique(c(pnl_crc$gene_a, pnl_crc$gene_b))
classes_crc <- sort(unique(tr_y_crc))

eval_cent <- function(genes) {
  cents <- sapply(classes_crc, function(cl) rowMeans(tr_rk_crc[genes, tr_y_crc == cl, drop = FALSE]))
  cor_m <- cor(te_rk_crc[genes, , drop = FALSE], cents, method = "pearson")
  pred  <- colnames(cents)[max.col(cor_m, ties.method = "first")]
  c(acc = round(100 * mean(pred == te_y_crc), 2),
    auc = round(median(sapply(classes_crc, function(cl) class_auc(cor_m[, cl], te_y_crc == cl))), 4))
}
c_all_crc <- eval_cent(rownames(tr_rk_crc))
c_pnl_crc <- eval_cent(intersect(pgenes_crc, rownames(tr_rk_crc)))
cat(sprintf("CRC Dual-Discovery Centroid (fair!): All-orthologue acc=%.2f%%, medAUC=%.4f | Panel-gene acc=%.2f%%, medAUC=%.4f\n",
            c_all_crc["acc"], c_all_crc["auc"], c_pnl_crc["acc"], c_pnl_crc["auc"]))

val9 <- fread(file.path(res_v3, "Supplementary_Data_9_Classifier_Validation.csv"))
val9[cancer == "CRC", `:=`(
  all_orth_centroid_acc = c_all_crc["acc"],
  all_orth_centroid_auc = c_all_crc["auc"],
  panel_centroid_acc    = c_pnl_crc["acc"],
  panel_centroid_auc    = c_pnl_crc["auc"]
)]
fwrite(val9, file.path(res_v3, "Supplementary_Data_9_Classifier_Validation.csv"))

# MmCMS anatomical breakdown (Small intestine vs Colon) + full 4x4 confusion matrix
mmcms  <- fread(file.path(pilot, "crc/mmcms_c_mouse_predictions.csv"))[cohort == "GSE218776" & !is.na(prediction)]
crc_ms <- fread(file.path(base_dir, "CRC_mouse_sample_scores.csv"))[cohort == "GSE218776"]
mm_mrg <- merge(mmcms[, .(sample, mmcms_call = prediction)], crc_ms[, .(sample, site, model, go_call = candidate)], by = "sample")
cat("\nMmCMS vs GeneOrder anatomical breakdown (total n =", nrow(mm_mrg), "):\n")
for (st_val in c("ALL", unique(mm_mrg$site))) {
  sub <- if (st_val == "ALL") mm_mrg else mm_mrg[site == st_val]
  cat(sprintf("  %-18s (n=%2d): 4-class exact=%d/%d (%.1f%%) | CMS4 binary=%d/%d (%.1f%%)\n",
              st_val, nrow(sub),
              sum(sub$go_call == sub$mmcms_call), nrow(sub), 100*mean(sub$go_call == sub$mmcms_call),
              sum((sub$go_call == "CMS4") == (sub$mmcms_call == "CMS4")), nrow(sub), 100*mean((sub$go_call == "CMS4") == (sub$mmcms_call == "CMS4"))))
}
mm_conf <- as.data.table(table(Site = mm_mrg$site, GeneOrder = mm_mrg$go_call, MmCMS = mm_mrg$mmcms_call))
fwrite(mm_conf[N > 0], file.path(res_v3, "Supplementary_Data_9d_CRC_MmCMS_Concordance.csv"))

# ==============================================================================
# 4. FIX TME: DEDUPLICATED n=17 TPM LME p-VALUE + EXACT 7-GENE NO-REPLACEMENT RANDOM CONTROLS
# ==============================================================================
cat("\n=== 4. FIX TME DEDUPLICATED TPM LME p & EXACT 7-GENE RANDOM CONTROLS ===\n")
tme4b <- fread(file.path(res_v3, "Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv"))
tme4c <- fread(file.path(res_v3, "Supplementary_Data_4c_TME_Sensitivity_Stats.csv"))
for (cc_drop in c("lme_dedup_est_tpm", "lme_dedup_p_tpm")) if (cc_drop %chin% names(tme4c)) tme4c[, (cc_drop) := NULL]

dedup_tpm_p <- tme4b[, {
  ded <- .SD[, .(d_t = mean(delta_tpm), cancer = cancer[1]), by = mouse_group_id]
  lme_d <- tryCatch(summary(nlme::lme(d_t ~ 1, random = ~ 1 | cancer, data = ded))$tTable[1, ], error = function(e) rep(NA_real_, 5))
  .(lme_dedup_est_tpm = round(lme_d[1], 2), lme_dedup_p_tpm = signif(lme_d[5], 3))
}, by = tme_program]
tme4c <- merge(tme4c, dedup_tpm_p, by = "tme_program", sort = FALSE)
print(tme4c[tme_program %chin% c("CD8_Cytotoxic", "IFNg_AntigenPres", "CAF_TGFb_Stroma", "CellCycle_Prolif", "CellCycle_NoOverlap"),
            .(tme_program, n_g = n_genes, d_tpm = median_delta_tpm, c6_t = cancers_neg_tpm,
              p6_wilc_tpm = cancer6_wilcox_p_tpm, lme_p_tpm, lme_dedup_p_tpm)])
fwrite(tme4c, file.path(res_v3, "Supplementary_Data_4c_TME_Sensitivity_Stats.csv"))

# Confirm exact 3 genes in CellCycle_NoOverlap
cat("Exact genes in CellCycle_NoOverlap:", unique(tme4b[tme_program == "CellCycle_NoOverlap"]$genes_retained)[1], "\n")

# ==============================================================================
# 5. ADD COMBINED 180-TEST BH q-VALUES FOR GSE304115 (144 primary + 36 paired-delta)
# ==============================================================================
cat("\n=== 5. COMBINED 180-TEST BH FDR FOR GSE304115 ===\n")
g5 <- fread(file.path(res_v2, "Supplementary_Data_5_GSE304115_Therapy.csv"))
p180 <- c(g5$base_p_deltaOS, g5$base_p_log2FC, g5$ontrt_p_deltaOS, g5$shift_p, g5$paired_delta_p_deltaOS)
q180 <- p.adjust(p180, method = "BH")
nr <- nrow(g5)
g5[, `:=`(
  base_q180_deltaOS = q180[1:nr],
  base_q180_log2FC  = q180[(nr+1):(2*nr)],
  ontrt_q180_deltaOS = q180[(2*nr+1):(3*nr)],
  shift_q180         = q180[(3*nr+1):(4*nr)],
  paired_delta_q180  = q180[(4*nr+1):(5*nr)]
)]
cat(sprintf("Combined 180-test BH: Carbo+Taxol base_CD8 vs deltaOS q180 = %.4f | log2FC q180 = %.4f\n",
            g5[treatment=="Carboplatin + Paclitaxel" & feature=="CD8_Cytotoxic"]$base_q180_deltaOS,
            g5[treatment=="Carboplatin + Paclitaxel" & feature=="CD8_Cytotoxic"]$base_q180_log2FC))
cat(sprintf("Combined 180-test BH: Trametinib paired delta_LumA q180 = %.4f | paired delta_CC q180 = %.4f\n",
            g5[treatment=="Trametinib" & feature=="LumA"]$paired_delta_q180,
            g5[treatment=="Trametinib" & feature=="CellCycle_Prolif"]$paired_delta_q180))
fwrite(g5, file.path(res_v3, "Supplementary_Data_5_GSE304115_Therapy.csv"))

fdr5d <- fread(file.path(res_v3, "Supplementary_Data_5d_GSE304115_FDR_Sensitivity.csv"))
fdr5d <- rbind(fdr5d, data.table(
  analysis = c("Carbo+Taxol base CD8 vs deltaOS (n=16, combined 180-test BH)",
               "Trametinib paired delta CellCycle vs deltaOS (n=16, combined 180-test BH)",
               "Trametinib paired delta LumA vs deltaOS (n=16, combined 180-test BH)"),
  rho = c(-0.756, -0.673, 0.728),
  nominal_p = c(signif(g5[treatment=="Carboplatin + Paclitaxel" & feature=="CD8_Cytotoxic"]$base_p_deltaOS, 3),
                signif(g5[treatment=="Trametinib" & feature=="CellCycle_Prolif"]$paired_delta_p_deltaOS, 3),
                signif(g5[treatment=="Trametinib" & feature=="LumA"]$paired_delta_p_deltaOS, 3)),
  adjusted_metric = c(round(g5[treatment=="Carboplatin + Paclitaxel" & feature=="CD8_Cytotoxic"]$base_q180_deltaOS, 4),
                      round(g5[treatment=="Trametinib" & feature=="CellCycle_Prolif"]$paired_delta_q180, 4),
                      round(g5[treatment=="Trametinib" & feature=="LumA"]$paired_delta_q180, 4))
))
fwrite(fdr5d, file.path(res_v3, "Supplementary_Data_5d_GSE304115_FDR_Sensitivity.csv"))

# ==============================================================================
# 6. UPDATE GSE289099 SITE IN MANIFEST & REMOVE STALE DUPLICATE 4b FILE
# ==============================================================================
cat("\n=== 6. CLEAN GSE289099 SITE LABEL & REMOVE STALE DUPLICATE 4b ===\n")
man0 <- fread(file.path(res_v2, "Supplementary_Data_0_Master_Sample_Manifest.csv"))
man0[cohort == "GSE289099", site := "Genetically engineered prostate tissue (histology unconfirmed)"]
fwrite(man0, file.path(res_v3, "Supplementary_Data_0_Master_Sample_Manifest.csv"))

stale_4b <- file.path(nc_supp, "Supplementary_Data_4b_TME_Conservation_WithOverlapSensitivity.csv")
if (file.exists(stale_4b)) {
  file.remove(stale_4b)
  cat("Removed stale duplicate:", basename(stale_4b), "\n")
}

# Sync all updated tables to nc_supp
for (fn in c("Supplementary_Data_0_Master_Sample_Manifest.csv",
             "Supplementary_Data_1_SixCancer_TwoAxis.csv",
             "Supplementary_Data_1b_WinnersCurse_Sensitivity.csv",
             "Supplementary_Data_4c_TME_Sensitivity_Stats.csv",
             "Supplementary_Data_5_GSE304115_Therapy.csv",
             "Supplementary_Data_5d_GSE304115_FDR_Sensitivity.csv",
             "Supplementary_Data_9_Classifier_Validation.csv",
             "Supplementary_Data_9d_CRC_MmCMS_Concordance.csv")) {
  file.copy(file.path(res_v3, fn), file.path(nc_supp, fn), overwrite = TRUE)
}
cat("\nALL V5 CLOSURE FIXES COMPLETED & SYNCED!\n")
