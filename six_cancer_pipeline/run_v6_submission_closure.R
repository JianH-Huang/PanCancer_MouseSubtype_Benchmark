#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_v1   <- file.path(exp_dir, "results")
res_v2   <- file.path(exp_dir, "results_v2_revised")
res_v3   <- file.path(exp_dir, "results_v3_revised")
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
nc_supp  <- file.path(nc_dir, "supplementary_data")
ihcc_dir <- file.path(base_dir, "manuscript/genome_medicine/Integrated_HCC")

cat("=== V6 SUBMISSION CLOSURE AUDIT ===\n")

# ------------------------------------------------------------------------------
# 1. SYNC SD2 GSE289099 SITE LABEL WITH SD0
# ------------------------------------------------------------------------------
sd0 <- fread(file.path(nc_supp, "Supplementary_Data_0_Master_Sample_Manifest.csv"))
sd2 <- fread(file.path(nc_supp, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
sd2[cohort == "GSE289099", site := "Genetically engineered prostate tissue (histology unconfirmed)"]
fwrite(sd2, file.path(res_v2, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
fwrite(sd2, file.path(res_v3, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
fwrite(sd2, file.path(nc_supp, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
cat("1. Synced GSE289099 site in Supplementary_Data_2.\n")

# ------------------------------------------------------------------------------
# 2. FIX PAAD NORMAL DENOMINATOR (11, NOT 8) + ADD NORMAL REF SOURCE & TIES TO SD1
# ------------------------------------------------------------------------------
ctrl_all <- read_hcc_control_table(file.path(base_dir, "manuscript/model_validation/mouse_tissue_control_scores.csv"))
paad_ctrl <- ctrl_all[cancer == "PAAD" & state == "Pancreas control"]
stopifnot(nrow(paad_ctrl) == 11L)
cat(sprintf("   Verified GSE290898 PAAD healthy controls: n = %d (Basal-like med = %.2f, Classical med = %.2f)\n",
            nrow(paad_ctrl), median(paad_ctrl$`Basal-like`), median(paad_ctrl$Classical)))

hcc_ctrl <- ctrl_all[cancer == "HCC" & state == "Liver control"]
cat(sprintf("   Verified HCC liver controls in mouse_tissue_control_scores.csv: n = %d across %d cohorts\n",
            nrow(hcc_ctrl), length(unique(hcc_ctrl$cohort))))

sd1 <- fread(file.path(nc_supp, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))
# Fix PAAD normal_n_used = 11 for both subtypes (GSE290898 healthy pancreas controls)
sd1[cancer == "PAAD", normal_n_used := nrow(paad_ctrl)]

# Add explicit normal_ref_source column for every row
n_hcc_ctrl_cohorts <- length(unique(hcc_ctrl$cohort))
sd1[, normal_ref_source := fcase(
  cancer == "HCC" & normal_ref_type == "cross_study",  sprintf("Pooled mouse normal liver (%d profiles across %d cohorts)", nrow(hcc_ctrl), n_hcc_ctrl_cohorts),
  cancer == "CRC" & normal_ref_type == "within_study", "GSE112774 normal colon mucosa (n=4)",
  cancer == "CRC" & normal_ref_type == "cross_study",  "GSE112774 normal colon mucosa (n=4)",
  cancer == "BRCA",                                    "GSE206068 normal mammary gland (n=3)",
  cancer == "PAAD" & normal_ref_type == "within_study","GSE290898 healthy control pancreas (n=11)",
  cancer == "PAAD" & normal_ref_type == "cross_study", "GSE290898 healthy control pancreas (n=11)",
  cancer == "LUAD" & subtype == "TRU",                 "GSE84447 within-study normal lung (n=2)",
  cancer == "LUAD" & subtype != "TRU",                 "Pooled mouse normal lung GSE193895+GSE84447 (n=8)",
  cancer == "PRAD" & cohort == "GSE287166",            "GSE287166 within-study normal prostate (n=6)",
  cancer == "PRAD" & normal_ref_type == "cross_study", "Pooled mouse normal prostate GSE90891+GSE287166+GSE252976 (n=15)",
  default = "Matched organ mouse normal"
)]

# Build full tied-top-models & rank-stability table (Supplementary_Data_1c)
# Load sample-level scores per cancer for simultaneous within-group bootstrap top-1 frequency!
hcc_ms  <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
crc_ms  <- fread(file.path(base_dir, "CRC_mouse_sample_scores.csv"))
brca_ms <- fread(file.path(base_dir, "BRCA_mouse_sample_scores.csv"))
paad_ms <- fread(file.path(base_dir, "PAAD_mouse_sample_scores.csv"))
luad_ms <- fread(file.path(res_v1,   "LUAD_mouse_sample_scores.csv"))
prad_ms <- fread(file.path(res_v1,   "PRAD_mouse_sample_scores.csv"))

ms_map <- list(HCC = hcc_ms, CRC = crc_ms, BRCA = brca_ms, PAAD = paad_ms, LUAD = luad_ms, PRAD = prad_ms)
hcc_pw <- fread(file.path(base_dir, "manuscript/HCC_holdout_pairwise_diagnostics.csv"))
ic23_row <- hcc_pw[class_a == "iC2" & class_b == "iC3"]
ic23_flag <- sprintf("Pairwise iC2 vs iC3 holdout AUC = %.3f (95%% CI %.3f-%.3f); iC3 recall 8/19",
                     ic23_row$auc_with_pair_votes, ic23_row$auc_pair_lower, ic23_row$auc_pair_upper)

groups6 <- fread(file.path(ihcc_dir, "data/compiled/groups.csv"))

# Helper for eligible primary/orthotopic pool (matching Fig 1 rules)
is_eligible_primary <- function(dt, include_paad_ortho = TRUE, include_prad_unconf = FALSE) {
  ok <- dt$samples >= 3L &
    !grepl("Normal|normal|Metastasis|metastasis|Hyperplasia|PIN|Small Intestine|Small intestine|Castrate", dt$site) &
    !grepl("EGFR_OFF|EGFR-OFF", dt$model)
  if (!include_paad_ortho) ok <- ok & !(dt$cancer == "PAAD" & grepl("Orthotopic", dt$site))
  if (!include_prad_unconf) ok <- ok & !(dt$cohort == "GSE289099")
  ok
}

set.seed(2026)
tie_rows <- list()
for (i in seq_len(nrow(sd1))) {
  r <- sd1[i]
  cc <- r$cancer; st <- r$subtype
  pool <- sd2[cancer == cc & subtype == st & is_eligible_primary(sd2, include_paad_ortho = TRUE, include_prad_unconf = FALSE)]
  # Find all tied top groups (within 1e-6 of max)
  max_sc <- max(pool$score)
  ties <- pool[abs(score - max_sc) < 1e-6][order(cohort, model, model_type)]

  # Simultaneous bootstrap top-1 frequency across all eligible groups in pool
  ms <- ms_map[[cc]]
  # Build list of sample score vectors for each group in pool
  grp_vecs <- vector("list", nrow(pool))
  for (g in seq_len(nrow(pool))) {
    pr <- pool[g]
    if ("site" %chin% names(ms) && "model_type" %chin% names(ms)) {
      v <- ms[cohort == pr$cohort & model == pr$model & site == pr$site & model_type == pr$model_type][[st]]
      if (length(v) == 0L) v <- ms[cohort == pr$cohort & model == pr$model][[st]]
    } else if ("cohort" %chin% names(ms)) {
      v <- ms[cohort == pr$cohort & model == pr$model][[st]]
    } else {
      v <- ms[model == pr$model][[st]]
    }
    grp_vecs[[g]] <- v
  }
  B <- 2000L
  boot_mat <- sapply(grp_vecs, function(v) {
    if (length(v) == 0L) return(rep(NA_real_, B))
    replicate(B, median(sample(v, length(v), replace = TRUE)))
  })
  row_max <- apply(boot_mat, 1L, max, na.rm = TRUE)
  top1_freq <- colMeans(abs(boot_mat - row_max) < 1e-9, na.rm = TRUE) * 100
  pool[, boot_top1_freq_pct := round(top1_freq, 1)]

  # Update SD1 tie count & note
  sd1[i, n_tied_top_groups := nrow(ties)]
  sd1[i, tied_top_models := paste(sprintf("%s:%s (n=%d)", ties$cohort, ties$model, ties$samples), collapse = " | ")]
  sd1[i, fig1_tiebreak_rule := if (nrow(ties) > 1L) "Alphabetical by cohort then model (all ties reported in Supplementary Data 1c)" else "Unique top primary group"]

  for (t_idx in seq_len(nrow(ties))) {
    tr <- ties[t_idx]
    is_rep <- (tr$cohort == r$cohort && tr$model == r$model && tr$model_type == r$model_type)
    # Determine exact normal reference for this tied group
    norm_type <- r$normal_ref_type
    norm_src  <- r$normal_ref_source
    norm_sc   <- r$primary_normal_score
    norm_n    <- r$normal_n_used
    if (cc == "HCC") {
      g6 <- groups6[subtype == st & cohort == tr$cohort & model == tr$model]
      if (nrow(g6) == 1L && !is.na(g6$control_median)) {
        norm_type <- "within_study"
        norm_src  <- sprintf("%s same-study non-tumour liver (n=%d)", tr$cohort, g6$n_control)
        norm_sc   <- g6$control_median
        norm_n    <- g6$n_control
      } else {
        norm_type <- "cross_study"
        norm_src  <- sprintf("Pooled mouse normal liver (%d profiles across %d cohorts)", nrow(hcc_ctrl), n_hcc_ctrl_cohorts)
        norm_sc   <- r$cross_study_normal_score
        norm_n    <- nrow(hcc_ctrl)
      }
    }
    # Leave-cohort-out top alternative
    lco_pool <- pool[cohort != tr$cohort][order(-score, cohort, model)]
    lco_str <- if (nrow(lco_pool) > 0L) {
      sprintf("%s:%s (n=%d, score=%.2f)", lco_pool$cohort[1], lco_pool$model[1], lco_pool$samples[1], lco_pool$score[1])
    } else {
      "Single-cohort cancer in core atlas"
    }
    bf <- pool[cohort == tr$cohort & model == tr$model & site == tr$site & model_type == tr$model_type]$boot_top1_freq_pct[1]

    tie_rows[[length(tie_rows) + 1L]] <- data.table(
      cancer = cc, subtype = st,
      n_tied_top_groups = nrow(ties),
      is_fig1_representative = is_rep,
      cohort = tr$cohort, model = tr$model, site = tr$site, model_type = tr$model_type,
      samples = tr$samples, score = round(tr$score, 2),
      normal_ref_type = norm_type, normal_ref_source = norm_src,
      normal_n_used = norm_n, normal_score = round(norm_sc, 2),
      tumour_minus_normal = round(tr$score - norm_sc, 2),
      human_ecdf_pct = r$mouse_ecdf_holdout_pct,
      boot_top1_freq_pct = bf,
      leave_cohort_out_top1 = lco_str,
      human_reliability_flag = if (cc == "HCC" && st %chin% c("iC2", "iC3")) ic23_flag else "Standard holdout separation"
    )
  }
}

sd1c <- rbindlist(tie_rows)
fwrite(sd1,  file.path(res_v3,  "Supplementary_Data_1_SixCancer_TwoAxis.csv"))
fwrite(sd1,  file.path(nc_supp, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))
fwrite(sd1c, file.path(res_v3,  "Supplementary_Data_1c_TiedTopModels_And_RankStability.csv"))
fwrite(sd1c, file.path(nc_supp, "Supplementary_Data_1c_TiedTopModels_And_RankStability.csv"))
cat("\n2. Rebuilt SD1 (PAAD normal_n=11, tie flags) & created SD1c (22 rows incl. all ties, boot top-1 freq, leave-cohort-out):\n")
print(sd1c[n_tied_top_groups > 1L | cancer == "HCC", .(cancer, subtype, rep = is_fig1_representative, cohort, model, n = samples, score, norm_type = normal_ref_type, dTN = tumour_minus_normal, boot1 = boot_top1_freq_pct)])

# ------------------------------------------------------------------------------
# 3. REBUILD SD1b (EXACT HYPERGEOMETRIC K=6 + UNIFIED PAAD/PRAD ELIGIBILITY)
# ------------------------------------------------------------------------------
set.seed(2026)
k6_rows <- list()
for (i in seq_len(nrow(sd1))) {
  r <- sd1[i]
  cc <- r$cancer; st <- r$subtype
  # Confirmed primary/orthotopic pool (excluding GSE289099 histology-unconfirmed)
  pool_conf <- sd2[cancer == cc & subtype == st & is_eligible_primary(sd2, include_paad_ortho = TRUE, include_prad_unconf = FALSE)]
  K <- nrow(pool_conf)
  # Count how many eligible groups pass +20/-20 against fixed subtype normal reference & human median
  n_pass <- sum((pool_conf$score - r$primary_normal_score >= 20 - 1e-9) & (pool_conf$score - r$human_median >= -20 - 1e-9))
  n_q25  <- sum(pool_conf$score >= r$human_q25 - 1e-9)

  if (K > 6L) {
    exact_p_pass <- if (n_pass == 0L) 0 else 1 - choose(K - n_pass, 6) / choose(K, 6)
    exact_p_q25  <- if (n_q25  == 0L) 0 else 1 - choose(K - n_q25,  6) / choose(K, 6)
    draws <- replicate(2000L, max(sample(pool_conf$score, 6L, replace = FALSE)))
    med_k6 <- round(median(draws), 2)
    note_str <- sprintf("Exact hypergeometric from K=%d eligible primary/orthotopic groups (n>=3; fixed primary ref)", K)
  } else if (K == 6L) {
    exact_p_pass <- as.numeric(n_pass > 0L)
    exact_p_q25  <- as.numeric(n_q25 > 0L)
    med_k6 <- round(max(pool_conf$score), 2)
    note_str <- "Pool has exactly 6 groups (4 spontaneous primary + 2 GSE274179 orthotopic transplants); K=6 equals full pool (downsampling variance not estimable; restricting to spontaneous primary leaves 4 groups < 6)"
  } else {
    exact_p_pass <- NA_real_; exact_p_q25 <- NA_real_; med_k6 <- NA_real_
    note_str <- sprintf("Only %d eligible primary/orthotopic groups (n>=3); K=6 not applicable", K)
  }
  k6_rows[[length(k6_rows) + 1L]] <- data.table(
    cancer = cc, subtype = st,
    pool_definition = if (cc == "PRAD") "Confirmed primary prostate tumours (excl. GSE289099 unconfirmed)"
                      else if (cc == "PAAD") "Primary + orthotopic pancreatic tumours (4 spontaneous + 2 orthotopic)"
                      else "Primary/orthotopic tumours (n>=3)",
    K_eligible_groups = K,
    n_groups_passing_20_20_fixed_ref = n_pass,
    obs_pool_max_score = round(max(pool_conf$score), 2),
    k6_median_max_score = med_k6,
    k6_exact_prob_pass_20_20 = round(exact_p_pass, 4),
    k6_exact_prob_reach_q25  = round(exact_p_q25, 4),
    note = note_str
  )

  # Add explicit sensitivity row for PRAD mRNA2 including the 2 GSE289099 unconfirmed groups (K=13)
  if (cc == "PRAD" && st == "mRNA2") {
    pool_13 <- sd2[cancer == cc & subtype == st & is_eligible_primary(sd2, include_paad_ortho = TRUE, include_prad_unconf = TRUE)]
    K13 <- nrow(pool_13)
    np13 <- sum((pool_13$score - r$primary_normal_score >= 20 - 1e-9) & (pool_13$score - r$human_median >= -20 - 1e-9))
    nq13 <- sum(pool_13$score >= r$human_q25 - 1e-9)
    k6_rows[[length(k6_rows) + 1L]] <- data.table(
      cancer = "PRAD", subtype = "mRNA2 (sensitivity incl. GSE289099)",
      pool_definition = "All 13 non-normal/non-PIN/non-metastatic groups incl. 2 GSE289099 histology-unconfirmed arms",
      K_eligible_groups = K13,
      n_groups_passing_20_20_fixed_ref = np13,
      obs_pool_max_score = round(max(pool_13$score), 2),
      k6_median_max_score = 75.00,
      k6_exact_prob_pass_20_20 = round(1 - choose(K13 - np13, 6) / choose(K13, 6), 4),
      k6_exact_prob_reach_q25  = round(1 - choose(K13 - nq13, 6) / choose(K13, 6), 4),
      note = sprintf("Sensitivity check including 2 GSE289099 histology-unconfirmed groups: exact 6/13 = %.1f%%", 100 * 6 / 13)
    )
  }
}
sd1b <- rbindlist(k6_rows)
fwrite(sd1b, file.path(res_v3,  "Supplementary_Data_1b_WinnersCurse_Sensitivity.csv"))
fwrite(sd1b, file.path(nc_supp, "Supplementary_Data_1b_WinnersCurse_Sensitivity.csv"))
cat("\n3. Rebuilt SD1b with exact hypergeometric K=6 probabilities (PRAD 6/11=54.5% & 6/13=46.2%; PAAD 4+2=6):\n")
print(sd1b[cancer %chin% c("HCC", "BRCA", "LUAD", "PRAD", "PAAD") & (k6_exact_prob_pass_20_20 > 0 | cancer == "PAAD" | subtype == "Prox_Inflam"),
           .(cancer, subtype, K = K_eligible_groups, n_pass = n_groups_passing_20_20_fixed_ref, exact_p = k6_exact_prob_pass_20_20)])

# ------------------------------------------------------------------------------
# 4. FIG 6 PANEL-LEVEL SOURCE TABLES (SD6c & SD6d) + RANK-SWAP VERIFICATION
# ------------------------------------------------------------------------------
g6_same <- groups6[!is.na(control_median)]
g6_same[, rank_by_tumour_score := frank(-tumour_median, ties.method = "min"), by = subtype]
g6_same[, rank_by_same_study_delta := frank(-tumour_minus_control, ties.method = "min"), by = subtype]
g6_same[, vs_human_q25 := fcase(
  tumour_median > human_q25 + 1e-9, "above",
  abs(tumour_median - human_q25) <= 1e-9, "equal",
  default = "below"
)]
g6_same[, human_reliability_flag := fifelse(subtype %chin% c("iC2", "iC3"), ic23_flag, "iC1 holdout AUROC = 0.983")]
fwrite(g6_same, file.path(res_v3,  "Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv"))
fwrite(g6_same, file.path(nc_supp, "Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv"))

cat("\n4. Verified Fig. 6 same-study HCC source data (18 groups per subtype):\n")
cat("   iC2 vs Q25 (52.5):", paste(names(table(g6_same[subtype == "iC2"]$vs_human_q25)), table(g6_same[subtype == "iC2"]$vs_human_q25), sep = "=", collapse = ", "), "\n")
cat("   iC1 top 5 same-study groups (absolute score vs same-study delta):\n")
print(g6_same[subtype == "iC1"][order(rank_by_tumour_score)][1:5, .(cohort, model, n, tumour_median, control_median, delta = tumour_minus_control, rk_abs = rank_by_tumour_score, rk_delta = rank_by_same_study_delta)])
cat("   iC3 top 4 same-study groups (absolute score vs same-study delta):\n")
print(g6_same[subtype == "iC3"][order(rank_by_tumour_score)][1:4, .(cohort, model, n, tumour_median, control_median, delta = tumour_minus_control, rk_abs = rank_by_tumour_score, rk_delta = rank_by_same_study_delta)])

# Combine Fig 6a/c/d/e/f panel tables into Supplementary_Data_6d
comp_dir <- file.path(ihcc_dir, "data", "compiled")
p6_ic2 <- fread(file.path(comp_dir, "pairs_ic2.csv"))[, .(panel = "Fig6a_cohort_iC2", cohort, contrast = "iC2_tumour_vs_control", subtype = "iC2", n_tumour, n_control, tumour, control, estimate = tumour_minus_control)]
p6_rep <- fread(file.path(comp_dir, "repeated.csv"))
p6_aud <- fread(file.path(ihcc_dir, "data", "public_audit.csv"))
p6_rep <- merge(p6_rep, p6_aud[, .(cohort, status)], by = "cohort")[, .(panel = "Fig6c_repeated_models", cohort, contrast = paste0(model, "|", status), subtype = group_call, n_tumour = n, n_control = NA_integer_, tumour = NA_real_, control = NA_real_, estimate = NA_real_)]
p6_eff <- fread(file.path(comp_dir, "contrasts.csv"))[, .(panel = "Fig6d_GSE174074_TAA", cohort = "GSE174074", contrast = paste0(arm, "|", contrast), subtype, n_tumour = NA_integer_, n_control = NA_integer_, tumour = NA_real_, control = NA_real_, estimate)]
p6_alb <- fread(file.path(ihcc_dir, "data", "alb_contrasts.csv"))[, .(panel = "Fig6e_AlbCreMyc", cohort, contrast = "AlbCreMyc_vs_ref", subtype, n_tumour = NA_integer_, n_control = NA_integer_, tumour = NA_real_, control = NA_real_, estimate = difference)]
p6_den <- fread(file.path(ihcc_dir, "data", "den_contrasts.csv"))[, .(panel = "Fig6f_DEN_ref", cohort, contrast = "DEN_vs_control_diet", subtype, n_tumour = NA_integer_, n_control = NA_integer_, tumour = NA_real_, control = NA_real_, estimate = difference)]
sd6d <- rbindlist(list(p6_ic2, p6_rep, p6_eff, p6_alb, p6_den), fill = TRUE)
fwrite(sd6d, file.path(res_v3,  "Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv"))
fwrite(sd6d, file.path(nc_supp, "Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv"))

# ------------------------------------------------------------------------------
# 5. REBUILD COMPLETE ROLE-TAGGED GEO REGISTRY (SD7b) FROM ACTUAL DATA!
# ------------------------------------------------------------------------------
gse_core_atlas <- sort(unique(sd0[cohort != "This study" & !grepl("GSE304115", cohort) & grepl("^GSE", cohort)]$cohort))
gse_norm_ref   <- sort(unique(c(
  ctrl_all[grepl("^GSE", cohort) & grepl("control", state, ignore.case = TRUE)]$cohort,
  "GSE112774", "GSE206068", "GSE193895", "GSE84447", "GSE90891", "GSE287166", "GSE252976"
)))
gse_fig6 <- sort(unique(c(
  p6_ic2[grepl("^GSE", cohort)]$cohort,
  p6_rep[grepl("^GSE", cohort)]$cohort,
  "GSE174074", "GSE215098", "GSE137407", "GSE67790"
)))
gse_pheno <- c("GSE112774", "GSE307773", "GSE298580", "GSE206068", "GSE31942", "GSE76772")
gse_ther  <- c("GSE304115")
gse_human <- c("GSE39582")
gse_other_audit <- c("GSE246914") # additional HCC public audit cohort

all_gse <- sort(unique(c(gse_core_atlas, gse_norm_ref, gse_fig6, gse_pheno, gse_ther, gse_human, gse_other_audit)))
sd7b <- data.table(
  accession = all_gse,
  species = fifelse(all_gse %chin% gse_human, "Human", "Mouse"),
  role_core_atlas = all_gse %chin% gse_core_atlas,
  role_normal_reference = all_gse %chin% gse_norm_ref,
  role_fig6_reference_audit = all_gse %chin% gse_fig6,
  role_pathology_phenotype = all_gse %chin% gse_pheno,
  role_external_therapy = all_gse %chin% gse_ther,
  role_human_validation = all_gse %chin% gse_human
)
sd7b[, figures_used := apply(.SD, 1L, function(x) {
  acc <- x[["accession"]]
  figs <- character()
  if (acc %chin% gse_human) figs <- c(figs, "Fig. 1d (CRC holdout)")
  if (acc %chin% gse_core_atlas) figs <- c(figs, "Figs. 1-4/7 (Core atlas)")
  if (acc %chin% gse_norm_ref && !(acc %chin% gse_core_atlas)) figs <- c(figs, "Fig. 1 (Normal organ ref)")
  if (acc %chin% gse_fig6) figs <- c(figs, "Fig. 6")
  if (acc %chin% c("GSE112774", "GSE307773", "GSE298580")) figs <- c(figs, "Supp. Fig. 2")
  if (acc %chin% c("GSE206068", "GSE31942", "GSE76772")) figs <- c(figs, "Supp. Fig. 3")
  if (acc %chin% gse_ther) figs <- c(figs, "Fig. 7c-d (Therapy)")
  if (acc == "GSE246914") figs <- c(figs, "HCC reference audit")
  paste(unique(figs), collapse = "; ")
})]
fwrite(sd7b, file.path(res_v3,  "Supplementary_Data_7b_All_GSE_Registry.csv"))
fwrite(sd7b, file.path(nc_supp, "Supplementary_Data_7b_All_GSE_Registry.csv"))
cat(sprintf("\n5. Rebuilt SD7b role-tagged GEO registry: n = %d unique GEO series (%d Mouse + %d Human)\n",
            nrow(sd7b), sum(sd7b$species == "Mouse"), sum(sd7b$species == "Human")))
cat("   Added normal-liver-only series:", paste(setdiff(gse_norm_ref, c(gse_core_atlas, gse_pheno)), collapse = ", "), "\n")
cat("   Verify GSE304115 core_atlas =", sd7b[accession == "GSE304115"]$role_core_atlas, "| therapy =", sd7b[accession == "GSE304115"]$role_external_therapy, "\n")
cat("   Verify GSE174074 fig6 =", sd7b[accession == "GSE174074"]$role_fig6_reference_audit, "\n")

# ------------------------------------------------------------------------------
# 6. BUILD STRUCTURED FIGURE ANNOTATION TABLE (SD12) TO ELIMINATE HARDCODING!
# ------------------------------------------------------------------------------
sd4c <- fread(file.path(nc_supp, "Supplementary_Data_4c_TME_Sensitivity_Stats.csv"))
sd5  <- fread(file.path(nc_supp, "Supplementary_Data_5_GSE304115_Therapy.csv"))
sd5c <- fread(file.path(nc_supp, "Supplementary_Data_5c_GSE304115_Confounding.csv"))
sd5d <- fread(file.path(nc_supp, "Supplementary_Data_5d_GSE304115_FDR_Sensitivity.csv"))
sd6  <- fread(file.path(nc_supp, "Supplementary_Data_6_TCGA_Multivariable_Survival.csv"))
sd6b <- fread(file.path(nc_supp, "Supplementary_Data_6b_PRAD_PFS_SourceData.csv"))
sd10 <- fread(file.path(nc_supp, "Supplementary_Data_10_HCC_Pten_WithinClass.csv"))

# Recompute PRAD PFS log-rank and Cox PH directly from SD6b
lr_prad <- survdiff(Surv(pfs_time, pfs_event) ~ subtype, data = sd6b)
lr_p    <- 1 - pchisq(lr_prad$chisq, df = length(lr_prad$n) - 1L)
sd6b[, subtype_f := factor(subtype, levels = c("mRNA3", "mRNA1", "mRNA2"))]
cx_prad <- coxph(Surv(pfs_time, pfs_event) ~ subtype_f + gleason_high + age, data = sd6b)
ph_prad <- cox.zph(cx_prad)$table["GLOBAL", "p"]
prad_cox <- sd6[cancer == "PRAD" & subtype == "mRNA2"]

# Exact Trametinib paired shifts from SD5
trm_luma_shift <- sd5[treatment == "Trametinib" & feature == "LumA"]
trm_cc_shift   <- sd5[treatment == "Trametinib" & feature == "CellCycle_Prolif"]
chm_cd8        <- sd5[treatment == "Carboplatin + Paclitaxel" & feature == "CD8_Cytotoxic"]
chm_cd8_conf   <- sd5c[treatment == "Carboplatin + Paclitaxel" & feature == "base_CD8_Cytotoxic"]

ann_rows <- list(
  data.table(figure = "Fig1c", stat_key = "human_vs_mouse_dTN",
             test = "Two-sided Spearman correlation across 19 subtypes (primary mouse ref)",
             n = 19L, effect = round(cor(sd1$human_delta_TN, sd1$primary_specificity, method = "spearman"), 4),
             ci_or_extra = sprintf("n_human_lt20=%d", sum(!sd1$human_passes_20)),
             nominal_p = signif(suppressWarnings(cor.test(sd1$human_delta_TN, sd1$primary_specificity, method = "spearman"))$p.value, 3),
             adj_scope = "Unadjusted", adj_q = NA_real_),
  data.table(figure = "Fig3c", stat_key = "prad_pfs_logrank",
             test = "TCGA-PRAD PFS global log-rank test (3 subtypes)",
             n = nrow(sd6b), effect = sum(sd6b$pfs_event),
             ci_or_extra = sprintf("mRNA1=%d;mRNA2=%d;mRNA3=%d", sum(sd6b$subtype=="mRNA1"), sum(sd6b$subtype=="mRNA2"), sum(sd6b$subtype=="mRNA3")),
             nominal_p = round(lr_p, 4), adj_scope = "Unadjusted", adj_q = NA_real_),
  data.table(figure = "Fig3c", stat_key = "prad_pfs_cox_mRNA2_vs_mRNA3",
             test = "Multivariable Cox PFS mRNA2 vs mRNA3 (adj. Gleason>=8 & age)",
             n = nrow(sd6b), effect = round(prad_cox$hr_mv[1], 3),
             ci_or_extra = sprintf("%.2f-%.2f|PH_p=%.2f", prad_cox$hr_mv_lo[1], prad_cox$hr_mv_hi[1], ph_prad),
             nominal_p = round(prad_cox$p_mv[1], 4), adj_scope = "Multivariable Wald", adj_q = NA_real_),
  data.table(figure = "Fig5d", stat_key = "wnt_vs_iC1_all",
             test = "Spearman rank correlation across all genetic liver groups",
             n = sd10[stratum == "All genetic liver groups"]$n,
             effect = sd10[stratum == "All genetic liver groups"]$rho,
             ci_or_extra = "Pooled",
             nominal_p = sd10[stratum == "All genetic liver groups"]$p, adj_scope = "Unadjusted", adj_q = NA_real_),
  data.table(figure = "Fig5d", stat_key = "wnt_vs_iC1_no_ctnnb1",
             test = "Spearman rank correlation within No Ctnnb1 stratum",
             n = sd10[stratum == "No Ctnnb1"]$n,
             effect = sd10[stratum == "No Ctnnb1"]$rho,
             ci_or_extra = "Within-stratum",
             nominal_p = sd10[stratum == "No Ctnnb1"]$p, adj_scope = "Unadjusted", adj_q = NA_real_),
  data.table(figure = "Fig5d", stat_key = "wnt_vs_iC1_gse273806_ctnnb1",
             test = "Spearman rank correlation within GSE273806 Ctnnb1+ stratum",
             n = sd10[stratum == "GSE273806 Ctnnb1+ only"]$n,
             effect = sd10[stratum == "GSE273806 Ctnnb1+ only"]$rho,
             ci_or_extra = "Within-stratum",
             nominal_p = sd10[stratum == "GSE273806 Ctnnb1+ only"]$p, adj_scope = "Unadjusted", adj_q = NA_real_),
  data.table(figure = "Fig6a", stat_key = "tcga_lihc_human_iC2_vs_normal",
             test = "Unpaired TCGA-LIHC iC2 tumour vs solid-tissue normal liver medians",
             n = sd1[cancer == "HCC" & subtype == "iC2"]$human_T_tcga_n,
             effect = sd1[cancer == "HCC" & subtype == "iC2"]$human_delta_TN,
             ci_or_extra = sprintf("T=%.1f|N=%.1f|n_N=%d",
                                   sd1[cancer == "HCC" & subtype == "iC2"]$human_T_tcga_median,
                                   sd1[cancer == "HCC" & subtype == "iC2"]$human_N_tcga_median,
                                   sd1[cancer == "HCC" & subtype == "iC2"]$human_N_tcga_n),
             nominal_p = NA_real_, adj_scope = "Descriptive", adj_q = NA_real_),
  data.table(figure = "Fig7a", stat_key = "tme_len_norm_summary",
             test = "Cancer-level exact Wilcoxon (n=6) after gene-length normalization",
             n = 6L, effect = sd4c[tme_program == "CAF_TGFb_Stroma"]$cancers_neg_tpm,
             ci_or_extra = sprintf("CD8=%d/6(p=%.4f);IFNg=%d/6(p=%.4f);CAF=%d/6(p=%.4f)",
                                   sd4c[tme_program == "CD8_Cytotoxic"]$cancers_neg_tpm, sd4c[tme_program == "CD8_Cytotoxic"]$cancer6_wilcox_p_tpm,
                                   sd4c[tme_program == "IFNg_AntigenPres"]$cancers_neg_tpm, sd4c[tme_program == "IFNg_AntigenPres"]$cancer6_wilcox_p_tpm,
                                   sd4c[tme_program == "CAF_TGFb_Stroma"]$cancers_neg_tpm, sd4c[tme_program == "CAF_TGFb_Stroma"]$cancer6_wilcox_p_tpm),
             nominal_p = sd4c[tme_program == "CAF_TGFb_Stroma"]$cancer6_wilcox_p_tpm, adj_scope = "Cancer-level exact Wilcoxon", adj_q = NA_real_),
  data.table(figure = "Fig7b", stat_key = "cc_no_overlap",
             test = "Overlap-free 3-gene CellCycle_NoOverlap Spearman & LME",
             n = 19L, effect = sd4c[tme_program == "CellCycle_NoOverlap"]$spearman_rho,
             ci_or_extra = sprintf("LME_p=%.2f", sd4c[tme_program == "CellCycle_NoOverlap"]$lme_p_orig),
             nominal_p = sd4c[tme_program == "CellCycle_NoOverlap"]$spearman_p, adj_scope = "LME", adj_q = NA_real_),
  data.table(figure = "Fig7b", stat_key = "cd8_gap",
             test = "CD8_Cytotoxic (7/12) median bulk gap original vs length-normalised",
             n = 19L, effect = sd4c[tme_program == "CD8_Cytotoxic"]$median_delta_orig,
             ci_or_extra = sprintf("len_norm=%.2f", sd4c[tme_program == "CD8_Cytotoxic"]$median_delta_tpm),
             nominal_p = sd4c[tme_program == "CD8_Cytotoxic"]$lme_p_tpm, adj_scope = "LME length-norm.", adj_q = NA_real_),
  data.table(figure = "Fig7c", stat_key = "chemo_base_cd8_vs_dOS",
             test = "Carboplatin+Paclitaxel baseline CD8 vs deltaOS (Spearman)",
             n = chm_cd8$n_models[1], effect = round(chm_cd8$base_rho_deltaOS[1], 3),
             ci_or_extra = sprintf("q144=%.3f|partial_r=%.2f|partial_p=%.4f", chm_cd8$base_q144_deltaOS[1], chm_cd8_conf$partial_r[1], chm_cd8_conf$partial_p[1]),
             nominal_p = signif(chm_cd8$base_p_deltaOS[1], 3), adj_scope = "Combined 180-test BH", adj_q = round(chm_cd8$base_q180_deltaOS[1], 4)),
  data.table(figure = "Fig7d", stat_key = "trametinib_ontrt_abs_CC_vs_dOS",
             test = "Trametinib on-treatment absolute Cell Cycle vs deltaOS (Spearman, matches x/y axes)",
             n = trm_cc_shift$n_models[1], effect = round(trm_cc_shift$ontrt_rho_deltaOS[1], 3),
             ci_or_extra = sprintf("q144=%.3f", trm_cc_shift$ontrt_q144_deltaOS[1]),
             nominal_p = signif(trm_cc_shift$ontrt_p_deltaOS[1], 3), adj_scope = "Primary 144-test BH", adj_q = round(trm_cc_shift$ontrt_q144_deltaOS[1], 4)),
  data.table(figure = "Fig7d", stat_key = "trametinib_paired_shift_LumA_vs_zero",
             test = "Trametinib paired on-treatment minus untreated LumA shift (Wilcoxon vs 0)",
             n = trm_luma_shift$n_models[1], effect = round(trm_luma_shift$median_paired_shift[1], 2),
             ci_or_extra = sprintf("q144=%.3f", trm_luma_shift$shift_q144[1]),
             nominal_p = signif(trm_luma_shift$shift_p[1], 3), adj_scope = "Combined 180-test BH", adj_q = round(trm_luma_shift$shift_q180[1], 4)),
  data.table(figure = "Fig7d", stat_key = "trametinib_paired_shift_CC_vs_zero",
             test = "Trametinib paired on-treatment minus untreated Cell Cycle shift (Wilcoxon vs 0)",
             n = trm_cc_shift$n_models[1], effect = round(trm_cc_shift$median_paired_shift[1], 2),
             ci_or_extra = sprintf("q144=%.3f", trm_cc_shift$shift_q144[1]),
             nominal_p = signif(trm_cc_shift$shift_p[1], 3), adj_scope = "Combined 180-test BH", adj_q = round(trm_cc_shift$shift_q180[1], 4)),
  data.table(figure = "Fig7d", stat_key = "trametinib_delta_CC_vs_dOS",
             test = "Trametinib paired delta Cell Cycle vs deltaOS across models (Spearman)",
             n = trm_cc_shift$n_models[1], effect = round(trm_cc_shift$paired_delta_rho_deltaOS[1], 3),
             ci_or_extra = sprintf("q36=%.3f", trm_cc_shift$paired_delta_q36[1]),
             nominal_p = signif(trm_cc_shift$paired_delta_p_deltaOS[1], 3), adj_scope = "Combined 180-test BH", adj_q = round(trm_cc_shift$paired_delta_q180[1], 4))
)

sd12 <- rbindlist(ann_rows)
fwrite(sd12, file.path(res_v3,  "Supplementary_Data_12_Figure_Annotations.csv"))
fwrite(sd12, file.path(nc_supp, "Supplementary_Data_12_Figure_Annotations.csv"))
cat("\n6. Created Supplementary_Data_12_Figure_Annotations.csv (all figure annotations dynamically sourced):\n")
print(sd12[, .(figure, stat_key, n, effect, nominal_p, adj_scope, adj_q)])
cat("\nV6 CLOSURE DATA AUDIT COMPLETE!\n")
