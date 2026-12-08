#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_dir  <- file.path(exp_dir, "results_v2_revised")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

project  <- normalizePath(file.path(base_dir, "../../../../.."))
pilot    <- file.path(base_dir, "../pancancer_mouse_subtype_pilot_2026-11-24")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "fit_gene_order.R"))

# ==============================================================================
# 1. BUILD SINGLE UNIFIED SAMPLE-LEVEL MANIFEST & EXACT 5-TUPLE GROUP COUNTS
# ==============================================================================
cat("\n=== 1. UNIFIED MASTER SAMPLE MANIFEST ===\n")
manifest_list <- list()
atlas_list    <- list()
overview_list <- list()

for (cc in c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")) {
  ms_path <- if (cc == "HCC") hcc_input_path("HCC_mouse_sample_scores.csv") else if (cc %in% c("LUAD", "PRAD")) file.path(exp_dir, "results", paste0(cc, "_mouse_sample_scores.csv")) else file.path(base_dir, paste0(cc, "_mouse_sample_scores.csv"))
  at_path <- if (cc == "HCC") hcc_input_path("HCC_model_by_subtype.csv") else if (cc %in% c("LUAD", "PRAD")) file.path(exp_dir, "results", paste0(cc, "_model_by_subtype.csv")) else file.path(base_dir, paste0(cc, "_model_by_subtype.csv"))
  hp_path <- if (cc %in% c("LUAD", "PRAD")) file.path(exp_dir, "results", paste0(cc, "_human_holdout_performance.csv")) else file.path(base_dir, paste0(cc, "_human_holdout_performance.csv"))

  ms <- fread(ms_path)
  at <- fread(at_path)
  hp <- fread(hp_path)

  # Identify the 5 uncertain-lesion KPCM samples in PAAD explicitly
  ms[, cancer := cc]
  ms[, atlas_role := fifelse(cc == "PAAD" & site == "25-week pancreas, lesion status uncertain",
                             "Excluded_uncertain_lesion",
                             fifelse(grepl("^Normal ", site, ignore.case = TRUE), "Core_normal_organ_control", "Core_tumour_or_lesion"))]
  manifest_list[[cc]] <- ms[, .(cancer, sample, cohort, model, site, model_type, atlas_role)]
  atlas_list[[cc]]    <- at

  ms_core <- ms[atlas_role != "Excluded_uncertain_lesion"]
  overview_list[[cc]] <- data.table(
    cancer = cc,
    core_mouse_samples = nrow(ms_core),
    excluded_uncertain_samples = sum(ms$atlas_role == "Excluded_uncertain_lesion"),
    core_mouse_cohorts = uniqueN(ms_core$cohort),
    core_groups_5tuple = uniqueN(ms_core[, .(cohort, model, site, model_type)]),
    human_holdout_n = sum(hp$patients),
    human_holdout_acc = round(100 * sum(hp$correct) / sum(hp$patients), 2),
    human_median_auc = round(median(hp$auc), 4)
  )
}

# Append external GSE304115 therapy cohort (309 profiles, distinct GSMs from GSE223630)
gse304_samp <- fread(file.path(exp_dir, "results/GSE304115_all309_scores.csv"))
gse304_man <- gse304_samp[, .(
  cancer = "BRCA", sample = gsm, cohort = "GSE304115", model = model,
  site = "Mammary tumor", model_type = paste0("Therapy_", treatment),
  atlas_role = fifelse(treatment == "Untreated", "External_therapy_untreated", "External_therapy_treated")
)]
# Verify zero GSM overlap between GSE223630 and GSE304115
brca_core_samps <- manifest_list[["BRCA"]]$sample
stopifnot(length(intersect(brca_core_samps, gse304_man$sample)) == 0L)

master_manifest <- rbindlist(c(manifest_list, list(GSE304115 = gse304_man)))
core_atlas      <- rbindlist(atlas_list, fill = TRUE)
overview_dt     <- rbindlist(overview_list)

# Verify exact parity between core_atlas unique 5-tuple sums and overview_dt!
atlas_check <- unique(core_atlas[, .(cancer, cohort, model, site, model_type, samples)])
parity <- atlas_check[, .(atlas_samples = sum(samples), atlas_groups = .N), by = cancer]
overview_dt <- merge(overview_dt, parity, by = "cancer", sort = FALSE)
stopifnot(all(overview_dt$core_mouse_samples == overview_dt$atlas_samples),
          all(overview_dt$core_groups_5tuple == overview_dt$atlas_groups))
cat("PARITY VERIFIED 100%:\n")
print(overview_dt)
cat("Core atlas classified profiles:", sum(overview_dt$core_mouse_samples),
    "| Core groups (5-tuple):", sum(overview_dt$core_groups_5tuple),
    "| Core cohorts:", sum(overview_dt$core_mouse_cohorts),
    "| Excluded uncertain KPCM:", sum(overview_dt$excluded_uncertain_samples),
    "| External GSE304115:", nrow(gse304_man), "(64 untreated + 245 treated)",
    "| Total classified mouse profiles:", sum(overview_dt$core_mouse_samples) + nrow(gse304_man), "across", sum(overview_dt$core_mouse_cohorts) + 1L, "cohorts\n")

fwrite(master_manifest, file.path(res_dir, "Supplementary_Data_0_Master_Sample_Manifest.csv"))
fwrite(core_atlas,      file.path(res_dir, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
fwrite(overview_dt,     file.path(res_dir, "Supplementary_Data_7_Cohort_Overview.csv"))

# ==============================================================================
# 2. EXACT TWO-AXIS TABLE WITH 5-TUPLE MODEL_TYPE KEY + THRESHOLD SENSITIVITY
# ==============================================================================
cat("\n=== 2. EXACT TWO-AXIS TABLE (WITH MODEL_TYPE KEY & THRESHOLD SENSITIVITY) ===\n")
two_axis <- fread(file.path(exp_dir, "results/six_cancer_two_axis_summary.csv"))

# Attach exact model_type and site for every one of the 19 subtypes directly from core_atlas!
exact_keys <- list()
for (i in seq_len(nrow(two_axis))) {
  r <- two_axis[i]
  cand <- core_atlas[cancer == r$cancer & subtype == r$subtype & cohort == r$cohort &
                     model == r$model & samples == r$samples & abs(score - r$score) < 0.05]
  if (nrow(cand) != 1L) {
    # tie-break primary site
    cand <- cand[grepl("Primary|Orthotopic|Mammary", site, ignore.case = TRUE)]
  }
  stopifnot(nrow(cand) == 1L)
  exact_keys[[i]] <- data.table(site = cand$site, model_type = cand$model_type)
}
ek_dt <- rbindlist(exact_keys)
two_axis[, `:=`(site = ek_dt$site, model_type = ek_dt$model_type)]
two_axis[, `:=`(
  pass_20_20 = (specificity >= 20) & (proximity >= -20),
  pass_15_15 = (specificity >= 15) & (proximity >= -15)
)]
print(two_axis[, .(cancer, subtype, cohort, model, model_type, samples, score = round(score,1),
                   normal = round(normal_score,1), spec = round(specificity,1), prox = round(proximity,1),
                   pass_20_20, pass_15_15)])
cat("Pass +20/-20:", sum(two_axis$pass_20_20), "/ 19 | Pass +15/-15:", sum(two_axis$pass_15_15), "/ 19\n")
cat("Raw Spearman(T, N):", round(cor(two_axis$score, two_axis$normal_score, method="spearman"), 3),
    "| Raw Spearman(T, Q25):", round(cor(two_axis$score, two_axis$human_q25, method="spearman"), 3), "\n")
fwrite(two_axis, file.path(res_dir, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))

# ==============================================================================
# 3. BUG-FIXED 6-CANCER TME CONSERVATION + 4 SENSITIVITY AUDITS
# ==============================================================================
cat("\n=== 3. BUG-FIXED 6-CANCER TME CONSERVATION (EXACT 5-TUPLE KEY) ===\n")
tme_sigs <- list(
  CD8_Cytotoxic      = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7", "IFNG", "TBX21", "EOMES", "CXCR3", "CD3D", "CD3E"),
  IFNg_AntigenPres   = c("STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1", "TAP1", "TAP2", "B2M", "PSMB8", "PSMB9", "CIITA"),
  Macrophage_Myeloid = c("CD68", "CSF1R", "CD163", "MRC1", "ITGAM", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCGR3A", "MARCO"),
  CAF_TGFb_Stroma    = c("FAP", "COL1A1", "COL1A2", "COL3A1", "POSTN", "FN1", "ACTA2", "PDGFRB", "TGFB1", "LOX", "MMP2", "TAGLN"),
  CellCycle_Prolif   = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BIRC5", "AURKA", "AURKB", "PCNA", "MCM2", "UBE2C", "NUSAP1")
)

# Check gene overlap between TME signatures and all 6 locked gene-order panels!
all_panel_genes <- list()
for (cc in c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")) {
  pp <- if (cc %in% c("LUAD", "PRAD")) file.path(exp_dir, "results", paste0(cc, "_learned_gene_pairs.csv")) else file.path(base_dir, paste0(cc, "_learned_gene_pairs.csv"))
  pnl <- fread(pp)
  all_panel_genes[[cc]] <- unique(c(pnl$gene_a, pnl$gene_b))
}
union_panel <- unique(unlist(all_panel_genes))
for (nm in names(tme_sigs)) {
  ov <- intersect(tme_sigs[[nm]], union_panel)
  cat(sprintf("  Panel overlap [%s]: %d/12 (%s)\n", nm, length(ov), paste(ov, collapse=",")))
}
# Create overlap-free proliferation signature too
tme_sigs_ext <- c(tme_sigs, list(
  CellCycle_NoOverlap = setdiff(tme_sigs$CellCycle_Prolif, union_panel),
  CD8_NoOverlap       = setdiff(tme_sigs$CD8_Cytotoxic, union_panel)
))

score_tme <- function(expr_mat, sig_list) {
  rk <- rank_expression(expr_mat)
  sapply(sig_list, function(gs) {
    g <- intersect(gs, rownames(rk))
    100 * colMeans(rk[g, , drop = FALSE])
  })
}

lp_bundle <- readRDS(file.path(exp_dir, "results/luad_prad_expression_bundle.rds"))

load_cancer_bundle <- function(cancer) {
  if (cancer == "HCC") {
    d <- load_hcc(project, map_file)
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class, platform = "TCGA")],
                              d$heldout_labels[, .(sample, subtype = class, platform = "TCGA")]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  if (cancer == "CRC") {
    d <- load_crc(project, pilot, map_file)
    # Keep TCGA and GSE39582 platform tags explicitly!
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class, platform = "TCGA_RNAseq")],
                              d$heldout_labels[, .(sample, subtype = class, platform = "GSE39582_Array")]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  if (cancer == "BRCA") {
    d <- load_brca(project, map_file, file.path(base_dir, "inputs"))
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class, platform = "TCGA")],
                              d$heldout_labels[, .(sample, subtype = class, platform = "TCGA")]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  if (cancer == "PAAD") {
    d <- load_paad(project, map_file, file.path(base_dir, "inputs"))
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class, platform = "TCGA")],
                              d$heldout_labels[, .(sample, subtype = class, platform = "TCGA")]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  d <- lp_bundle[[cancer]]
  list(hmat = d$human, hmeta = d$human_meta[, .(sample, subtype = class, platform = "TCGA")],
       mmat = d$mouse, mmeta = d$mouse_meta)
}

matched_rows <- list()
crc_platform_rows <- list()

for (cc in c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")) {
  obj <- load_cancer_bundle(cc)
  shared <- intersect(rownames(obj$hmat), rownames(obj$mmat))
  ht <- as.data.table(score_tme(obj$hmat[shared, , drop = FALSE], tme_sigs_ext))
  ht <- cbind(obj$hmeta, ht)
  mt <- as.data.table(score_tme(obj$mmat[shared, , drop = FALSE], tme_sigs_ext))
  mt <- cbind(obj$mmeta[, .(cohort, model, site, model_type, sample)], mt)

  # Human subtype medians (for CRC check TCGA-only vs Array-only too!)
  if (cc == "CRC") {
    crc_plat <- ht[, lapply(.SD, median), by = .(platform, subtype), .SDcols = names(tme_sigs)]
    crc_platform_rows[[1L]] <- crc_plat
  }
  # Use RNA-seq TCGA human reference consistently for CRC too (and record GSE39582 comparison!)
  ht_use <- if (cc == "CRC") ht[platform == "TCGA_RNAseq"] else ht
  h_med <- ht_use[, lapply(.SD, median), by = subtype, .SDcols = names(tme_sigs_ext)]

  # EXACT 5-TUPLE MATCH for every subtype in two_axis!
  ta_sub <- two_axis[cancer == cc]
  for (i in seq_len(nrow(ta_sub))) {
    r <- ta_sub[i]
    m_sub <- mt[cohort == r$cohort & model == r$model & site == r$site & model_type == r$model_type]
    stopifnot(nrow(m_sub) == r$samples)
    h_row <- h_med[subtype == r$subtype]
    stopifnot(nrow(h_row) == 1L)
    for (sig in names(tme_sigs_ext)) {
      matched_rows[[length(matched_rows) + 1L]] <- data.table(
        cancer = cc, subtype = r$subtype, cohort = r$cohort, model = r$model,
        site = r$site, model_type = r$model_type, mouse_samples = nrow(m_sub),
        mouse_group_id = paste(cc, r$cohort, r$model, r$site, r$model_type, sep = "|"),
        tme_program = sig,
        human_score = h_row[[sig]],
        mouse_score = median(m_sub[[sig]]),
        delta_mouse_minus_human = median(m_sub[[sig]]) - h_row[[sig]]
      )
    }
  }
}

tme_dt <- rbindlist(matched_rows)
fwrite(tme_dt[tme_program %chin% names(tme_sigs)], file.path(res_dir, "Supplementary_Data_4_TME_Conservation.csv"))
fwrite(tme_dt, file.path(res_dir, "Supplementary_Data_4b_TME_Conservation_WithOverlapSensitivity.csv"))

cat("\n--- VERIFY FIXED PAAD BASAL-LIKE (EXACT 4 GRADE-4 KPC SAMPLES) ---\n")
print(tme_dt[cancer == "PAAD" & subtype == "Basal-like" & tme_program %chin% names(tme_sigs),
             .(subtype, model, model_type, mouse_samples, tme_program, human = round(human_score,2), mouse = round(mouse_score,2), delta = round(delta_mouse_minus_human,2))])

cat("\n--- CRC PLATFORM CHECK (TCGA RNA-seq vs GSE39582 Array) ---\n")
print(crc_platform_rows[[1L]])

# Compute full TME stats: (a) all 19 subtypes, (b) unique mouse groups (n=17), (c) per-cancer medians (n=6), (d) LOCO range
tme_stats <- tme_dt[, {
  ct <- suppressWarnings(cor.test(human_score, mouse_score, method = "spearman"))
  wt <- suppressWarnings(wilcox.test(mouse_score, human_score, paired = TRUE))
  # Deduplicated by mouse_group_id (average human_score when 2 subtypes share 1 mouse group)
  dedup <- .SD[, .(human_score = mean(human_score), mouse_score = mean(mouse_score),
                   delta = mean(delta_mouse_minus_human)), by = mouse_group_id]
  wt_d <- suppressWarnings(wilcox.test(dedup$mouse_score, dedup$human_score, paired = TRUE))
  # Per-cancer medians (n=6 cancers)
  by_c <- .SD[, .(delta = median(delta_mouse_minus_human)), by = cancer]
  # Leave-one-cancer-out Spearman rho range
  loco_rhos <- sapply(unique(cancer), function(drop_c) {
    sub <- .SD[cancer != drop_c]
    cor(sub$human_score, sub$mouse_score, method = "spearman")
  })
  .(
    n_subtypes = .N,
    spearman_rho = round(as.numeric(ct$estimate), 3),
    spearman_p = signif(ct$p.value, 3),
    loco_rho_min = round(min(loco_rhos), 3),
    loco_rho_max = round(max(loco_rhos), 3),
    median_human = round(median(human_score), 2),
    median_mouse = round(median(mouse_score), 2),
    median_delta = round(median(delta_mouse_minus_human), 2),
    n_mouse_lower = sum(delta_mouse_minus_human < 0),
    paired_wilcoxon_p = signif(wt$p.value, 3),
    dedup_n = nrow(dedup),
    dedup_wilcoxon_p = signif(wt_d$p.value, 3),
    cancers_negative = sum(by_c$delta < 0),
    cancer_delta_range = sprintf("%.1f to %.1f", min(by_c$delta), max(by_c$delta))
  )
}, by = tme_program]
fwrite(tme_stats, file.path(res_dir, "Supplementary_Data_4c_TME_Sensitivity_Stats.csv"))
cat("\n--- BUG-FIXED TME CONSERVATION & SENSITIVITY SUMMARY ---\n")
print(tme_stats)

# ==============================================================================
# 4. GSE304115: EXACT 144-TEST BH FDR + ABSOLUTE VS PAIRED DELTA + MODEL SOURCE DATA
# ==============================================================================
cat("\n=== 4. GSE304115 THERAPY BH-ADJUSTED METRICS & PANEL SOURCE DATA ===\n")
mt304 <- fread(file.path(exp_dir, "results/GSE304115_model_by_treatment.csv"))
score_cols <- c("Basal", "Her2", "LumA", "LumB", "CD8_Cytotoxic", "IFNg_AntigenPres",
                "Macrophage_Myeloid", "CAF_TGFb_Stroma", "CellCycle_Prolif")
unt <- mt304[treatment == "Untreated"]
setnames(unt, c("n", "median_surv", score_cols), c("n_unt", "unt_surv", paste0("base_", score_cols)))

trt_arms <- c("anti-PD1 + anti-CTLA4", "Carboplatin + Paclitaxel", "Trametinib", "Erlotinib")
model_src_list <- list()
test_rows <- list()

for (arm in trt_arms) {
  sub <- merge(mt304[treatment == arm], unt[, c("model", "n_unt", "unt_surv", paste0("base_", score_cols)), with = FALSE], by = "model")
  sub <- sub[is.finite(median_surv) & is.finite(unt_surv)]
  sub[, `:=`(delta_os = median_surv - unt_surv, log2_os_fc = log2(median_surv / unt_surv))]
  for (sc in score_cols) {
    sub[, paste0("delta_", sc) := get(sc) - get(paste0("base_", sc))]
  }
  model_src_list[[arm]] <- sub

  for (sc in score_cols) {
    c_base  <- suppressWarnings(cor.test(sub[[paste0("base_", sc)]], sub$delta_os, method = "spearman"))
    c_bf    <- suppressWarnings(cor.test(sub[[paste0("base_", sc)]], sub$log2_os_fc, method = "spearman"))
    c_ontrt <- suppressWarnings(cor.test(sub[[sc]], sub$delta_os, method = "spearman"))
    c_delta <- suppressWarnings(cor.test(sub[[paste0("delta_", sc)]], sub$delta_os, method = "spearman"))
    wt      <- suppressWarnings(wilcox.test(sub[[sc]], sub[[paste0("base_", sc)]], paired = TRUE))
    test_rows[[length(test_rows) + 1L]] <- data.table(
      treatment = arm, feature = sc, n_models = nrow(sub),
      base_rho_deltaOS = as.numeric(c_base$estimate), base_p_deltaOS = c_base$p.value,
      base_rho_log2FC  = as.numeric(c_bf$estimate),   base_p_log2FC  = c_bf$p.value,
      ontrt_rho_deltaOS = as.numeric(c_ontrt$estimate), ontrt_p_deltaOS = c_ontrt$p.value,
      paired_delta_rho_deltaOS = as.numeric(c_delta$estimate), paired_delta_p_deltaOS = c_delta$p.value,
      median_paired_shift = median(sub[[paste0("delta_", sc)]]), shift_p = wt$p.value
    )
  }
}

corr144 <- rbindlist(test_rows)
# Apply BH FDR across the exact 144-test exploratory family (4 arms x 9 features x 4 core tests: base_deltaOS, base_log2FC, ontrt_deltaOS, shift_p)
p_vec144 <- c(corr144$base_p_deltaOS, corr144$base_p_log2FC, corr144$ontrt_p_deltaOS, corr144$shift_p)
q_vec144 <- p.adjust(p_vec144, method = "BH")
n_r <- nrow(corr144)
corr144[, `:=`(
  base_q144_deltaOS  = q_vec144[1:n_r],
  base_q144_log2FC   = q_vec144[(n_r+1):(2*n_r)],
  ontrt_q144_deltaOS = q_vec144[(2*n_r+1):(3*n_r)],
  shift_q144         = q_vec144[(3*n_r+1):(4*n_r)],
  # Separate BH across the 36 exploratory paired-delta vs deltaOS tests
  paired_delta_q36   = p.adjust(paired_delta_p_deltaOS, method = "BH")
)]

# Also check Carbo+Taxol without E0771
chm_noE <- model_src_list[["Carboplatin + Paclitaxel"]][model != "E0771"]
cat("Carboplatin+Paclitaxel baseline CD8 vs deltaOS WITHOUT E0771: rho =",
    round(cor(chm_noE$base_CD8_Cytotoxic, chm_noE$delta_os, method="spearman"), 3),
    "p =", signif(suppressWarnings(cor.test(chm_noE$base_CD8_Cytotoxic, chm_noE$delta_os, method="spearman")$p.value), 3), "\n")

fwrite(corr144, file.path(res_dir, "Supplementary_Data_5_GSE304115_Therapy.csv"))
fwrite(rbindlist(model_src_list), file.path(res_dir, "Supplementary_Data_5b_GSE304115_ModelLevel_SourceData.csv"))
cat("\n--- GSE304115 KEY ASSOCIATIONS WITH EXACT BH q-VALUES ---\n")
print(corr144[base_q144_deltaOS < 0.10 | shift_q144 < 0.10 | paired_delta_q36 < 0.10 |
              (treatment == "Trametinib" & feature %chin% c("CellCycle_Prolif", "LumA", "Her2")) |
              (treatment == "anti-PD1 + anti-CTLA4" & feature %chin% c("CD8_Cytotoxic", "IFNg_AntigenPres")),
              .(treatment, feature, n = n_models,
                base_r = round(base_rho_deltaOS,3), base_q144 = round(base_q144_deltaOS,3),
                ontrt_r = round(ontrt_rho_deltaOS,3), ontrt_q144 = round(ontrt_q144_deltaOS,3),
                d_r = round(paired_delta_rho_deltaOS,3), d_p = signif(paired_delta_p_deltaOS,3), d_q36 = round(paired_delta_q36,3),
                shift = round(median_paired_shift,2), shift_q144 = round(shift_q144,3))])

# ==============================================================================
# 5. TCGA-PRAD COX PH ASSUMPTION CHECK (cox.zph) & KM RISK TABLE SOURCE DATA
# ==============================================================================
cat("\n=== 5. TCGA-PRAD MULTIVARIABLE COX PH TEST & KM SOURCE DATA ===\n")
clin <- fread(file.path(exp_dir, "human/tcga_6cancer_clinical_survival.csv"))[cancer == "PRAD"]
psub <- fread(file.path(exp_dir, "human/tcga_prad_published_subtypes.csv"))[mRNA_cluster %in% 1:3,
              .(pat12 = substr(patient, 1L, 12L), subtype = paste0("mRNA", mRNA_cluster),
                gleason_high = as.integer(Reviewed_Gleason_sum >= 8))]
pm <- merge(psub, clin, by = "pat12")
pm[, `:=`(pfs_time = as.numeric(PFS_MONTHS), pfs_event = as.integer(grepl("^1:", PFS_STATUS)), age = as.numeric(AGE))]
pm <- pm[is.finite(pfs_time) & pfs_time > 0 & !is.na(pfs_event) & is.finite(age)]
pm[, subtype := relevel(factor(subtype), ref = "mRNA3")]
fit_prad <- coxph(Surv(pfs_time, pfs_event) ~ subtype + age + gleason_high, data = pm)
zph <- cox.zph(fit_prad)
print(zph)
fwrite(pm[, .(pat12, subtype, pfs_time, pfs_event, age, gleason_high)],
       file.path(res_dir, "Supplementary_Data_6b_PRAD_PFS_SourceData.csv"))

# ==============================================================================
# 6. GSE289099 EXACT 8-GSM TO RPKM COLUMN MAPPING TABLE
# ==============================================================================
gse289_map <- data.table(
  rpkm_col_index = 6:13,
  library_name   = paste0("1-105-", 1:8),
  gsm_accession  = c("GSM8783713", "GSM8783714", "GSM8783715", "GSM8783716",
                     "GSM8783709", "GSM8783710", "GSM8783711", "GSM8783712"),
  geo_title      = c(paste0("Transgenic mice, DOX_On_replicate ", 1:4),
                     paste0("Transgenic mice, DOX_Off_replicate ", 1:4)),
  experimental_arm = c(rep("Long-term ERG induction (DOX_On)", 4L),
                       rep("Long-term ERG induction + short-term withdrawal (DOX_Off)", 4L)),
  verified_erg_rpkm_NM_133659 = c(0.1343, 1.0425, 0.0452, 0.7753, 0.0, 0.0492, 0.0, 0.0)
)
fwrite(gse289_map, file.path(res_dir, "Supplementary_Data_8_GSE289099_ColumnMapping.csv"))
cat("\nALL REVISED COMPUTATIONS & AUDITS COMPLETED SUCCESSFULLY!\n")
