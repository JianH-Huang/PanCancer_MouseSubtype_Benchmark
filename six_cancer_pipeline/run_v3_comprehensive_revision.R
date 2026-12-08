#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(nlme)
  library(CMScaller)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_v1   <- file.path(exp_dir, "results")
res_v2   <- file.path(exp_dir, "results_v2_revised")
res_v3   <- file.path(exp_dir, "results_v3_revised")
nc_supp  <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36/supplementary_data")
project  <- normalizePath(file.path(base_dir, "../../../../.."))
pilot    <- file.path(base_dir, "../pancancer_mouse_subtype_pilot_2026-11-24")
tcga_dir <- file.path(project, "../Project_o/drug/PSPH/TCGAplot-main/data2/expdata")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

dir.create(res_v3, showWarnings = FALSE, recursive = TRUE)

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "fit_gene_order.R"))
source(file.path(base_dir, "gene_order_scores.R"))

two_axis <- fread(file.path(res_v2, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))
atlas    <- fread(file.path(res_v2, "Supplementary_Data_2_SixCancer_ModelAtlas.csv"))
manifest <- fread(file.path(res_v2, "Supplementary_Data_0_Master_Sample_Manifest.csv"))
lp_bundle <- readRDS(file.path(res_v1, "luad_prad_expression_bundle.rds"))

cancers6 <- c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")

# Helper: load TCGA subtypes
sub4 <- fread(file.path(exp_dir, "human/tcga_4cancer_subtypes.csv"))
sub4[cancer == "PAAD" & subtype == "1", subtype := "Basal-like"]
sub4[cancer == "PAAD" & subtype == "2", subtype := "Classical"]
sub4 <- sub4[subtype != "LowPurity"]
lsub <- fread(file.path(exp_dir, "human/tcga_luad_published_subtypes.csv"))
lsub <- lsub[expression_subtype %chin% c("TRU", "prox.-inflam", "prox.-prolif."),
             .(cancer = "LUAD", pat12 = substr(patient, 1L, 12L),
               subtype = fcase(expression_subtype == "TRU", "TRU",
                               expression_subtype == "prox.-inflam", "Prox_Inflam",
                               default = "Prox_Prolif"))]
psub <- fread(file.path(exp_dir, "human/tcga_prad_published_subtypes.csv"))
psub <- psub[mRNA_cluster %in% 1:3,
             .(cancer = "PRAD", pat12 = substr(patient, 1L, 12L),
               subtype = paste0("mRNA", mRNA_cluster))]
sub6 <- rbindlist(list(sub4, lsub, psub))

# ==============================================================================
# 1. FULL TCGA COAD/READ DRIVER MUTATION FREQUENCIES (Issue 8: replace n=61!)
# ==============================================================================
cat("\n=== 1. FULL TCGA COAD/READ CMS CLASSIFICATION & DRIVER MUTATIONS ===\n")
coad_m <- readRDS(file.path(tcga_dir, "COAD_expr_matrix.rds"))
read_m <- readRDS(file.path(tcga_dir, "READ_expr_matrix.rds"))
sh_cr  <- intersect(rownames(coad_m), rownames(read_m))
cr_m   <- cbind(coad_m[sh_cr, , drop = FALSE], read_m[sh_cr, , drop = FALSE])
cr_t   <- colnames(cr_m)[substr(colnames(cr_m), 14L, 15L) == "01"]
cr_t   <- cr_t[!duplicated(substr(cr_t, 1L, 12L))]
cr_mat <- cr_m[, cr_t, drop = FALSE]
# Check if log2 or linear for CMScaller (CMScaller expects RNAseq=TRUE for counts or RNAseq=FALSE for log2)
is_log <- max(cr_mat, na.rm = TRUE) < 50
cat("TCGA COAD+READ matrix:", nrow(cr_mat), "x", ncol(cr_mat), "| max =", round(max(cr_mat, na.rm=TRUE), 2), "| is_log =", is_log, "\n")
set.seed(2026)
cms_pred <- suppressMessages(CMScaller::CMScaller(cr_mat, RNAseq = !is_log, rowNames = "symbol", doPlot = FALSE, verbose = FALSE))
cms_dt <- data.table(sample = rownames(cms_pred), pat12 = substr(rownames(cms_pred), 1L, 12L),
                     subtype = as.character(cms_pred$prediction), fdr = cms_pred$FDR)
cms_dt <- cms_dt[subtype %chin% paste0("CMS", 1:4) & !is.na(fdr) & fdr < 0.05]
cat("High-confidence (FDR < 0.05) TCGA COAD/READ CMS calls:", nrow(cms_dt), "\n")
print(cms_dt[, .N, by = subtype][order(subtype)])

mut_json <- fromJSON(file.path(exp_dir, "human/tcga_coadread_pan_can_mutations.json"))
seq_pats <- unique(substr(mut_json$sequenced_samples, 1L, 12L))
mut_dt   <- as.data.table(mut_json$mutations)
cms_seq  <- cms_dt[pat12 %chin% seq_pats]
cat("Sequenced TCGA COAD/READ patients with CMS labels:", nrow(cms_seq), "\n")
print(cms_seq[, .N, by = subtype][order(subtype)])

crc_genes <- c("APC", "KRAS", "TP53", "BRAF", "PIK3CA", "SMAD4", "FBXW7")
crc_drv_rows <- list()
for (st in paste0("CMS", 1:4)) {
  pats <- cms_seq[subtype == st]$pat12
  for (gg in crc_genes) {
    n_mut <- uniqueN(mut_dt[gene == gg & patientId %chin% pats]$patientId)
    crc_drv_rows[[length(crc_drv_rows) + 1L]] <- data.table(
      cancer = "CRC", subtype = st, n_patients = length(pats), gene = gg,
      mut_pct = 100 * n_mut / length(pats), alt_pct = 100 * n_mut / length(pats)
    )
  }
}
crc_drv_new <- rbindlist(crc_drv_rows)
print(crc_drv_new[gene %chin% c("APC", "KRAS", "TP53", "BRAF", "PIK3CA")])

drv_all <- fread(file.path(res_v1, "six_cancer_tcga_driver_freqs.csv"))
drv_v3  <- rbind(drv_all[cancer != "CRC"], crc_drv_new)
fwrite(drv_v3, file.path(res_v3, "Supplementary_Data_3_TCGA_Drivers.csv"))

# ==============================================================================
# 2. UPGRADED TWO-REFERENCE + HUMAN T-N CALIBRATION + BOOTSTRAP CI + WITHIN-STUDY N
# ==============================================================================
cat("\n=== 2. HUMAN T-N CALIBRATION, PERCENTILES, BOOTSTRAP CI & WITHIN-STUDY N ===\n")
set.seed(2026)

# Count candidate tumour groups (n >= 3, primary/tumour) per cancer
grp_counts <- unique(manifest[atlas_role == "Core_tumour_or_lesion", .(cancer, cohort, model, site, model_type)])[, .(n_tumour_groups = .N), by = cancer]
norm_atlas <- atlas[grepl("Normal|control", site, ignore.case = TRUE) | grepl("Normal|control", model_type, ignore.case = TRUE)]

# Also load HCC & PAAD same-study normals from audit_mouse_negative_controls output
neg_ctrl_path <- file.path(base_dir, "manuscript/model_validation/mouse_tissue_control_scores.csv")
neg_ctrl <- if (file.exists(neg_ctrl_path)) read_hcc_control_table(neg_ctrl_path) else NULL

ta_rows <- list()
for (cc in cancers6) {
  pp <- if (cc %in% c("LUAD", "PRAD")) file.path(res_v1, paste0(cc, "_learned_gene_pairs.csv")) else file.path(base_dir, paste0(cc, "_learned_gene_pairs.csv"))
  panel <- fread(pp)
  classes <- sort(unique(c(panel$class_a, panel$class_b)))

  # TCGA expression matrix (same platform T & N!)
  if (cc == "HCC") {
    m <- readRDS(file.path(tcga_dir, "LIHC_expr_matrix.rds"))
  } else if (cc == "CRC") {
    m <- cr_m
  } else {
    m <- readRDS(file.path(tcga_dir, paste0(cc, "_expr_matrix.rds")))
  }
  panel_use <- panel[gene_a %chin% rownames(m) & gene_b %chin% rownames(m)]

  cn <- colnames(m)
  t_cols <- cn[substr(cn, 14L, 15L) == "01"]
  t_cols <- t_cols[!duplicated(substr(t_cols, 1L, 12L))]
  n_cols <- cn[substr(cn, 14L, 15L) == "11"]

  sc <- if (cc == "CRC") cms_dt[, .(cancer = "CRC", pat12, subtype)] else sub6[cancer == cc]
  sc[, sample := t_cols[match(pat12, substr(t_cols, 1L, 12L))]]
  sc <- sc[!is.na(sample)]

  rk <- rank_expression(m[, c(sc$sample, n_cols), drop = FALSE])
  sc_mat <- votes(rk, panel_use, classes)
  t_scores <- sc_mat[sc$sample, , drop = FALSE]
  n_scores <- sc_mat[n_cols, , drop = FALSE]

  hs_path <- if (cc %in% c("LUAD", "PRAD")) file.path(res_v1, paste0(cc, "_human_holdout_scores.csv")) else file.path(base_dir, paste0(cc, "_human_holdout_scores.csv"))
  hs_dt <- fread(hs_path)
  ms_path <- if (cc == "HCC") hcc_input_path("HCC_mouse_sample_scores.csv") else if (cc %in% c("LUAD", "PRAD")) file.path(res_v1, paste0(cc, "_mouse_sample_scores.csv")) else file.path(base_dir, paste0(cc, "_mouse_sample_scores.csv"))
  ms_dt <- fread(ms_path)

  for (st in classes) {
    r <- two_axis[cancer == cc & subtype == st]
    tv <- t_scores[sc$subtype == st, st]
    nv <- n_scores[, st]
    hv <- hs_dt[reference == st][[st]]

    # Mouse sample scores for top model -> bootstrap 95% CI
    mvals <- ms_dt[cohort == r$cohort & model == r$model & site == r$site & model_type == r$model_type][[st]]
    stopifnot(length(mvals) == r$samples)
    bmed <- replicate(2000L, median(sample(mvals, length(mvals), replace = TRUE)))

    # Within-study normal availability & sensitivity range
    ws_n <- NA_real_
    ref_type <- "cross_study"
    ref_range <- sprintf("%.1f", r$normal_score)
    if (cc %in% c("LUAD", "PRAD")) {
      an <- norm_atlas[cancer == cc & subtype == st]
      ref_range <- sprintf("%.1f-%.1f", min(an$score), max(an$score))
      wn <- an[cohort == r$cohort]
      if (nrow(wn) == 1L) {
        ws_n <- wn$score
        ref_type <- "within_study"
      }
    } else if (cc == "HCC" && !is.null(neg_ctrl)) {
      hn_all <- neg_ctrl[cancer == "HCC" & state == "Liver control", .(n = .N, med = median(get(st))), by = cohort]
      ref_range <- sprintf("%.1f-%.1f", min(hn_all$med), max(hn_all$med))
      wn <- hn_all[cohort == r$cohort]
      if (nrow(wn) == 1L) {
        ws_n <- wn$med
        ref_type <- "within_study"
      }
    } else if (cc == "PAAD" && !is.null(neg_ctrl)) {
      pn <- neg_ctrl[cancer == "PAAD" & state == "Pancreas control", .(med = median(get(st))), by = cohort]
      if (nrow(pn) >= 1L) {
        ref_range <- sprintf("%.1f", pn$med[1L])
        if (r$cohort == "GSE290898") { ws_n <- pn$med[1L]; ref_type <- "within_study" }
      }
    } else if (cc == "CRC" && r$cohort == "GSE112774") {
      # GSE112774 has 4 normal colon mucosa samples (same study!)
      ws_n <- r$normal_score
      ref_type <- "within_study"
    }

    h_dTN <- median(tv) - median(nv)
    h_iqr <- IQR(hv)
    ta_rows[[length(ta_rows) + 1L]] <- cbind(
      r,
      data.table(
        n_tumour_groups = grp_counts[cancer == cc]$n_tumour_groups,
        human_T_tcga_n = length(tv),
        human_N_tcga_n = length(nv),
        human_T_tcga_median = round(median(tv), 2),
        human_N_tcga_median = round(median(nv), 2),
        human_delta_TN = round(h_dTN, 2),
        human_passes_20 = (h_dTN >= 20),
        pct_human_T_below_N = round(100 * mean(tv < median(nv)), 1),
        subtype_class_by_human_TN = fifelse(h_dTN >= 20, "Tumour-elevated (human dTN>=+20)", "Normal-like/differentiated (human dTN<+20)"),
        mouse_T_ci_lo = round(quantile(bmed, 0.025), 2),
        mouse_T_ci_hi = round(quantile(bmed, 0.975), 2),
        mouse_spec_ci_lo = round(quantile(bmed, 0.025) - r$normal_score, 2),
        mouse_spec_ci_hi = round(quantile(bmed, 0.975) - r$normal_score, 2),
        mouse_prox_ci_lo = round(quantile(bmed, 0.025) - r$human_median, 2),
        mouse_prox_ci_hi = round(quantile(bmed, 0.975) - r$human_median, 2),
        human_holdout_iqr = round(h_iqr, 2),
        mouse_ecdf_holdout_pct = round(100 * mean(hv <= r$score), 1),
        mouse_z_iqr = round(if (h_iqr > 0) (r$score - median(hv)) / h_iqr else NA_real_, 2),
        normal_ref_type = ref_type,
        within_study_N = round(ws_n, 2),
        within_study_delta = round(r$score - ws_n, 2),
        normal_ref_cohort_range = ref_range
      )
    )
  }
}

ta_v3 <- rbindlist(ta_rows)
fwrite(ta_v3, file.path(res_v3, "Supplementary_Data_1_SixCancer_TwoAxis.csv"))
print(ta_v3[, .(cancer, subtype, h_dTN = human_delta_TN, h_ok20 = human_passes_20,
                m_T = round(score, 1), ci = sprintf("%.1f-%.1f", mouse_T_ci_lo, mouse_T_ci_hi),
                m_ecdf = mouse_ecdf_holdout_pct, zIQR = mouse_z_iqr,
                ref = normal_ref_type, ws_d = within_study_delta)])

# Winner's curse downsampling audit (subsample K=6 tumour groups per cancer, 1000 draws)
cat("\n--- 2B. WINNER'S CURSE DOWNSAMPLING AUDIT (K = 6 GROUPS PER CANCER) ---\n")
set.seed(2026)
wc_rows <- list()
for (i in seq_len(nrow(ta_v3))) {
  r <- ta_v3[i]
  sub_a <- atlas[cancer == r$cancer & subtype == r$subtype & samples >= 3L &
                 !grepl("Normal|control|Hyperplasia|PIN", site, ignore.case = TRUE)]
  K <- nrow(sub_a)
  if (K > 6L) {
    draws_max <- replicate(1000L, max(sample(sub_a$score, 6L, replace = FALSE)))
    p_pass20  <- mean((draws_max - r$normal_score) >= 20 & (draws_max - r$human_median) >= -20)
    p_ge25pct <- mean(draws_max >= r$human_q25)
    med_k6    <- median(draws_max)
  } else {
    p_pass20  <- as.numeric(r$pass_20_20)
    p_ge25pct <- as.numeric(r$reaches_patient_q25)
    med_k6    <- max(sub_a$score)
  }
  wc_rows[[i]] <- data.table(
    cancer = r$cancer, subtype = r$subtype, K_eligible_tumour_groups = K,
    obs_max_score = round(r$score, 2), k6_median_max_score = round(med_k6, 2),
    k6_prob_pass_20_20 = round(p_pass20, 3), k6_prob_reach_q25 = round(p_ge25pct, 3)
  )
}
wc_dt <- rbindlist(wc_rows)
fwrite(wc_dt, file.path(res_v3, "Supplementary_Data_1b_WinnersCurse_Sensitivity.csv"))
print(wc_dt[obs_max_score >= 55 | K_eligible_tumour_groups > 6])

# ==============================================================================
# 3. REVISED IMMUNE / TME AUDIT: STRICT (conf=1) vs RESTORED 1:1 (conf=0/1) + TPM + CONTROLS + LME
# ==============================================================================
cat("\n=== 3. IMMUNE / TME AUDIT (conf=1 vs conf=0/1, TRUE TPM, CONTROLS, CANCER-LEVEL & LME) ===\n")
comp <- fread(cmd = paste("gzip -dc", shQuote(file.path(base_dir, "inputs/wgEncodeGencodeCompVM25.txt.gz"))),
              select = c(2, 10, 11, 13))
setnames(comp, c("tx", "exonStarts", "exonEnds", "mouse_sym"))
calc_len <- function(s, e) {
  starts <- as.numeric(strsplit(sub(",$", "", s), ",", fixed = TRUE)[[1L]])
  ends   <- as.numeric(strsplit(sub(",$", "", e), ",", fixed = TRUE)[[1L]])
  sum(ends - starts)
}
comp[, tx_len := mapply(calc_len, exonStarts, exonEnds)]
mlen_raw <- comp[, .(mouse_len = median(tx_len)), by = mouse_sym]

# Build BOTH strict (conf=1) and all-one2one (conf=0/1) lookup maps
lk_all <- as.data.table(readRDS(map_file))
orth_anyconf <- function(mouse_col) {
  x <- lk_all[hsapiens_homolog_orthology_type == "ortholog_one2one",
              .(mouse = get(mouse_col), human_id = hsapiens_homolog_ensembl_gene,
                symbol = hsapiens_homolog_associated_gene_name)]
  x <- unique(x[!is.na(mouse) & nzchar(mouse) & !is.na(human_id) & nzchar(human_id) & !is.na(symbol) & nzchar(symbol)])
  uv <- function(z) !duplicated(z) & !duplicated(z, fromLast = TRUE)
  x[uv(mouse) & uv(human_id) & uv(symbol)]
}
omap_strict <- orthologues(map_file, "external_gene_name")
omap_any    <- orth_anyconf("external_gene_name")
mlen_strict <- merge(mlen_raw, omap_strict[, .(mouse_sym = mouse, symbol)], by = "mouse_sym")[, .(mouse_len = median(mouse_len)), by = symbol]

sigs <- list(
  CD8_Cytotoxic      = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7", "IFNG", "TBX21", "EOMES", "CXCR3", "CD3D", "CD3E"),
  IFNg_AntigenPres   = c("STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1", "TAP1", "TAP2", "B2M", "PSMB8", "PSMB9", "CIITA"),
  Macrophage_Myeloid = c("CD68", "CSF1R", "CD163", "MRC1", "ITGAM", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCGR3A", "MARCO"),
  CAF_TGFb_Stroma    = c("FAP", "COL1A1", "COL1A2", "COL3A1", "POSTN", "FN1", "ACTA2", "PDGFRB", "TGFB1", "LOX", "MMP2", "TAGLN"),
  CellCycle_Prolif   = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BIRC5", "AURKA", "AURKB", "PCNA", "MCM2", "UBE2C", "NUSAP1"),
  Housekeeping_Ctrl  = c("ACTB", "GAPDH", "HPRT1", "RPL13A", "RPLP0", "TBP", "YWHAZ", "PPIA", "PGK1", "SDHA", "UBC", "EEF1A1"),
  Ribosomal_Ctrl     = c("RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPS2", "RPS3", "RPS4X", "RPS6", "RPS8", "RPS18"),
  OXPHOS_Ctrl        = c("NDUFA1", "NDUFB1", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC1", "CYC1", "CS")
)

# Overlap-free CellCycle
union_panel <- unique(unlist(lapply(cancers6, function(cc) {
  pp <- if (cc %in% c("LUAD", "PRAD")) file.path(res_v1, paste0(cc, "_learned_gene_pairs.csv")) else file.path(base_dir, paste0(cc, "_learned_gene_pairs.csv"))
  p <- fread(pp); c(p$gene_a, p$gene_b)
})))
sigs$CellCycle_NoOverlap <- setdiff(sigs$CellCycle_Prolif, union_panel)

# Exact cohorts that are ALREADY length-normalized (FPKM/RPKM):
# GSE164758 (FPKM), GSE84447 (FPKM), GSE289099 (RPKM)
len_norm_cohorts <- c("GSE164758", "GSE84447", "GSE289099")

load_cancer_bundle <- function(cancer) {
  if (cancer == "HCC") {
    d <- load_hcc(project, map_file)
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class)], d$heldout_labels[, .(sample, subtype = class)]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  if (cancer == "CRC") {
    d <- load_crc(project, pilot, map_file)
    return(list(hmat = d$train[[1L]]$expression, hmeta = d$train[[1L]]$meta[, .(sample, subtype = class)],
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  if (cancer == "BRCA") {
    d <- load_brca(project, map_file, file.path(base_dir, "inputs"))
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class)], d$heldout_labels[, .(sample, subtype = class)]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  if (cancer == "PAAD") {
    d <- load_paad(project, map_file, file.path(base_dir, "inputs"))
    return(list(hmat = cbind(d$train[[1L]]$expression, d$holdout),
                hmeta = rbind(d$train[[1L]]$meta[, .(sample, subtype = class)], d$heldout_labels[, .(sample, subtype = class)]),
                mmat = d$mouse, mmeta = d$mouse_meta))
  }
  d <- lp_bundle[[cancer]]
  list(hmat = d$human, hmeta = d$human_meta[, .(sample, subtype = class)], mmat = d$mouse, mmeta = d$mouse_meta)
}

set.seed(2026)
tme_rows <- list()
rand_rows <- list()

for (cc in cancers6) {
  obj <- load_cancer_bundle(cc)
  shared <- intersect(rownames(obj$hmat), rownames(obj$mmat))
  shared_len <- intersect(shared, mlen_strict$symbol)

  hmat <- obj$hmat[shared_len, , drop = FALSE]
  mmat <- obj$mmat[shared_len, , drop = FALSE]
  h_rk <- rank_expression(hmat)
  m_rk <- rank_expression(mmat)

  # Convert ONLY non-length-normalized mouse cohorts to TPM
  mmat_tpm <- mmat
  gl_kb <- mlen_strict$mouse_len[match(shared_len, mlen_strict$symbol)] / 1000
  for (coh in unique(obj$mmeta$cohort)) {
    if (coh %chin% len_norm_cohorts) next
    idx_c <- which(obj$mmeta$cohort == coh)
    subv  <- mmat[, idx_c, drop = FALSE]
    if (min(subv) >= 0) {
      rpk <- subv / gl_kb
      cs <- colSums(rpk); cs[cs == 0] <- 1
      mmat_tpm[, idx_c] <- sweep(rpk, 2L, cs, "/") * 1e6
    }
  }
  m_rk_tpm <- rank_expression(mmat_tpm)

  # Random matched controls (100 sets each)
  h_mean_rk <- rowMeans(h_rk)
  cd8_g <- intersect(sigs$CD8_Cytotoxic, shared_len)
  cd8_lens <- mlen_strict$mouse_len[match(cd8_g, mlen_strict$symbol)]
  cd8_hrks <- h_mean_rk[cd8_g]
  all_lens <- mlen_strict$mouse_len[match(shared_len, mlen_strict$symbol)]
  pick_matched <- function(tvals, pvals) {
    lapply(1:100, function(b) unique(vapply(tvals, function(tv) sample(shared_len[order(abs(pvals - tv))[1:80]], 1L), character(1))))
  }
  rand_unif <- lapply(1:100, function(b) sample(shared_len, length(cd8_g)))
  rand_len  <- pick_matched(cd8_lens, all_lens)
  rand_hrk  <- pick_matched(cd8_hrks, h_mean_rk)

  ta_sub <- two_axis[cancer == cc]
  for (i in seq_len(nrow(ta_sub))) {
    r <- ta_sub[i]
    h_idx <- which(obj$hmeta$subtype == r$subtype)
    m_idx <- which(obj$mmeta$cohort == r$cohort & obj$mmeta$model == r$model &
                   obj$mmeta$site == r$site & obj$mmeta$model_type == r$model_type)
    stopifnot(length(m_idx) == r$samples)
    mgid <- paste(cc, r$cohort, r$model, r$site, r$model_type, sep = "|")

    for (nm in names(sigs)) {
      g <- intersect(sigs[[nm]], shared_len)
      hs <- median(100 * colMeans(h_rk[g, h_idx, drop = FALSE]))
      ms_o <- median(100 * colMeans(m_rk[g, m_idx, drop = FALSE]))
      ms_t <- median(100 * colMeans(m_rk_tpm[g, m_idx, drop = FALSE]))
      tme_rows[[length(tme_rows) + 1L]] <- data.table(
        cancer = cc, subtype = r$subtype, cohort = r$cohort, model = r$model,
        site = r$site, model_type = r$model_type, mouse_samples = r$samples,
        mouse_group_id = mgid, cohort_already_len_norm = (r$cohort %chin% len_norm_cohorts),
        tme_program = nm, n_genes_retained = length(g), genes_retained = paste(g, collapse = ";"),
        human_score = hs, mouse_score = ms_o, delta_mouse_minus_human = ms_o - hs,
        mouse_score_tpm = ms_t, delta_tpm = ms_t - hs
      )
    }

    eval_r <- function(rl, rrk) median(sapply(rl, function(gs) median(100 * colMeans(rrk[gs, m_idx, drop=FALSE])) - median(100 * colMeans(h_rk[gs, h_idx, drop=FALSE]))))
    rand_rows[[length(rand_rows) + 1L]] <- data.table(
      cancer = cc, subtype = r$subtype,
      rand_unif_orig = eval_r(rand_unif, m_rk), rand_unif_tpm = eval_r(rand_unif, m_rk_tpm),
      rand_len_orig  = eval_r(rand_len,  m_rk), rand_len_tpm  = eval_r(rand_len,  m_rk_tpm),
      rand_hrk_orig  = eval_r(rand_hrk,  m_rk), rand_hrk_tpm  = eval_r(rand_hrk,  m_rk_tpm)
    )
  }
}

tme_v3  <- rbindlist(tme_rows)
rand_v3 <- rbindlist(rand_rows)

# Compute cancer-level + LME (random intercept by cancer) + LOCO stats
tme_stats_v3 <- tme_v3[, {
  ct_o <- suppressWarnings(cor.test(human_score, mouse_score, method = "spearman"))
  ct_t <- suppressWarnings(cor.test(human_score, mouse_score_tpm, method = "spearman"))
  by_c_o <- .SD[, .(d = median(delta_mouse_minus_human)), by = cancer]
  by_c_t <- .SD[, .(d = median(delta_tpm)), by = cancer]
  # Mixed-effects model: delta ~ 1 + (1 | cancer)
  lme_o <- tryCatch(summary(nlme::lme(delta_mouse_minus_human ~ 1, random = ~ 1 | cancer, data = .SD))$tTable[1, ], error = function(e) rep(NA_real_, 5))
  lme_t <- tryCatch(summary(nlme::lme(delta_tpm ~ 1, random = ~ 1 | cancer, data = .SD))$tTable[1, ], error = function(e) rep(NA_real_, 5))
  # Deduplicated by mouse_group_id (n=17)
  ded <- .SD[, .(d_o = mean(delta_mouse_minus_human), d_t = mean(delta_tpm), cancer = cancer[1]), by = mouse_group_id]
  lme_ded_o <- tryCatch(summary(nlme::lme(d_o ~ 1, random = ~ 1 | cancer, data = ded))$tTable[1, ], error = function(e) rep(NA_real_, 5))
  loco_rhos <- sapply(unique(cancer), function(dc) cor(.SD[cancer != dc]$human_score, .SD[cancer != dc]$mouse_score, method = "spearman"))
  .(
    n_genes = median(n_genes_retained),
    spearman_rho = round(as.numeric(ct_o$estimate), 3),
    spearman_p = signif(ct_o$p.value, 3),
    loco_rho_range = sprintf("%.2f to %.2f", min(loco_rhos), max(loco_rhos)),
    median_human = round(median(human_score), 2),
    median_mouse_orig = round(median(mouse_score), 2),
    median_delta_orig = round(median(delta_mouse_minus_human), 2),
    n_lower19_orig = sum(delta_mouse_minus_human < 0),
    cancers_neg_orig = sum(by_c_o$d < 0),
    cancer6_sign_p_orig = round(binom.test(sum(by_c_o$d < 0), 6, 0.5)$p.value, 4),
    cancer6_wilcox_p_orig = round(suppressWarnings(wilcox.test(by_c_o$d)$p.value), 4),
    lme_est_orig = round(lme_o[1], 2),
    lme_p_orig = signif(lme_o[5], 3),
    lme_dedup_p_orig = signif(lme_ded_o[5], 3),
    median_delta_tpm = round(median(delta_tpm), 2),
    n_lower19_tpm = sum(delta_tpm < 0),
    cancers_neg_tpm = sum(by_c_t$d < 0),
    cancer6_sign_p_tpm = round(binom.test(sum(by_c_t$d < 0), 6, 0.5)$p.value, 4),
    cancer6_wilcox_p_tpm = round(suppressWarnings(wilcox.test(by_c_t$d)$p.value), 4),
    lme_est_tpm = round(lme_t[1], 2),
    lme_p_tpm = signif(lme_t[5], 3)
  )
}, by = tme_program]

print(tme_stats_v3[, .(tme_program, n_g = n_genes, rho = spearman_rho, d_orig = median_delta_orig,
                       c6_o = cancers_neg_orig, p6_o = cancer6_wilcox_p_orig, lme_p_o = lme_p_orig,
                       d_tpm = median_delta_tpm, c6_t = cancers_neg_tpm, p6_t = cancer6_wilcox_p_tpm, lme_p_t = lme_p_tpm)])

# Also check CD8 in conf=0/1 restored 1:1 orthologs (directly on HCC/BRCA/LUAD/PRAD/PAAD raw count files -> quick spot check on HCC & BRCA)
cat("\n--- 3B. RESTORED 1:1 ORTHOLOGUES (including conf=0: Cd8a, Ifng, Eomes, Mki67) SPOT CHECK ON HCC & BRCA ---\n")
# Check HCC (TCGA-LIHC vs GSE273806) and BRCA (TCGA-BRCA vs GSE223630)
for (cc_chk in c("HCC", "BRCA")) {
  if (cc_chk == "HCC") {
    m_raw <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))
    h_raw <- readRDS(file.path(tcga_dir, "LIHC_expr_matrix.rds"))
    m_any <- symbol_matrix(m_raw, rownames(m_raw), omap_any, "mouse")
    s_t   <- sub6[cancer == "HCC"]
    t_c   <- colnames(h_raw)[substr(colnames(h_raw), 14, 15) == "01"]
    t_c   <- t_c[!duplicated(substr(t_c, 1, 12))]
    h_use <- h_raw[, t_c[match(s_t$pat12, substr(t_c, 1, 12))][!is.na(match(s_t$pat12, substr(t_c, 1, 12)))], drop = FALSE]
    m_meta <- read_hcc_labels(project)
    m_samps <- m_meta[trimws(geo_accession) == "GSE273806" & GENOMTYPE == "Ctnnb1_Cdkn2a_Pten" & type == "Tumor"]$sample
    m_use <- m_any[, intersect(m_samps, colnames(m_any)), drop = FALSE]
    st_lbl <- "iC1 (Ctnnb1;Cdkn2a;Pten)"
  } else {
    h_raw <- readRDS(file.path(tcga_dir, "BRCA_expr_matrix.rds"))
    t_c   <- colnames(h_raw)[substr(colnames(h_raw), 14, 15) == "01"]
    t_c   <- t_c[!duplicated(substr(t_c, 1, 12))]
    s_t   <- sub6[cancer == "BRCA" & subtype == "Basal"]
    h_use <- h_raw[, na.omit(t_c[match(s_t$pat12, substr(t_c, 1, 12))]), drop = FALSE]
    cnt_b <- fread(cmd = paste("gzip -dc", shQuote(file.path(base_dir, "inputs/GSE223630_gene_counts.txt.gz"))), header = TRUE)
    mb_meta <- read_brca_geo_metadata(file.path(base_dir, "inputs"))
    mb_mat  <- as.matrix(cnt_b[, mb_meta$title, with = FALSE]); colnames(mb_mat) <- mb_meta$sample
    m_any   <- symbol_matrix(mb_mat, cnt_b[[1L]], omap_any, "mouse")
    m_use   <- m_any[, mb_meta[model == "2336"]$sample, drop = FALSE]
    st_lbl  <- "Basal (2336)"
  }
  sh_any <- intersect(rownames(h_use), rownames(m_use))
  hrk <- rank_expression(h_use[sh_any, , drop = FALSE])
  mrk <- rank_expression(m_use[sh_any, , drop = FALSE])
  g_cd8_any <- intersect(sigs$CD8_Cytotoxic, sh_any)
  g_cd8_str <- intersect(sigs$CD8_Cytotoxic, intersect(sh_any, omap_strict$symbol))
  d_any <- median(100 * colMeans(mrk[g_cd8_any, , drop=FALSE])) - median(100 * colMeans(hrk[g_cd8_any, , drop=FALSE]))
  d_str <- median(100 * colMeans(mrk[g_cd8_str, , drop=FALSE])) - median(100 * colMeans(hrk[g_cd8_str, , drop=FALSE]))
  cat(sprintf("  %-4s %-24s | strict (%d genes): delta=%+.2f | restored conf=0/1 (%d genes: %s): delta=%+.2f\n",
              cc_chk, st_lbl, length(g_cd8_str), d_str, length(g_cd8_any), paste(g_cd8_any, collapse=","), d_any))
}

fwrite(tme_v3[tme_program %chin% c("CD8_Cytotoxic", "IFNg_AntigenPres", "Macrophage_Myeloid", "CAF_TGFb_Stroma", "CellCycle_Prolif")],
       file.path(res_v3, "Supplementary_Data_4_TME_Conservation.csv"))
fwrite(tme_v3, file.path(res_v3, "Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv"))
fwrite(tme_stats_v3, file.path(res_v3, "Supplementary_Data_4c_TME_Sensitivity_Stats.csv"))
fwrite(rand_v3, file.path(res_v3, "Supplementary_Data_4d_TME_RandomGeneControls.csv"))

# ==============================================================================
# 4. CLASSIFIER CROSS-SPECIES VALIDATION (Issue 4: Neg Controls + 6-Cancer Centroid + MmCMS)
# ==============================================================================
cat("\n=== 4. CLASSIFIER VALIDATION (NEGATIVE CONTROLS, 6-CANCER CENTROID, MmCMS) ===\n")
set.seed(2026)

# Helper: nearest centroid classifier on within-sample ranks
centroid_eval <- function(train_rk, train_y, test_rk, test_y, mouse_rk, mouse_meta, panel_genes, classes) {
  run_one <- function(genes, label) {
    tr <- train_rk[genes, , drop = FALSE]
    te <- test_rk[genes, , drop = FALSE]
    mo <- mouse_rk[genes, , drop = FALSE]
    cents <- sapply(classes, function(cl) rowMeans(tr[, train_y == cl, drop = FALSE]))
    te_cor <- cor(te, cents, method = "pearson")
    te_pred <- colnames(cents)[max.col(te_cor, ties.method = "first")]
    mo_cor <- cor(mo, cents, method = "pearson")
    data.table(method = label, n_genes = length(genes),
               holdout_acc = round(100 * mean(te_pred == test_y), 2),
               holdout_median_auc = round(median(sapply(classes, function(cl) class_auc(te_cor[, cl], test_y == cl))), 4),
               mouse_cor_list = list(mo_cor))
  }
  list(all = run_one(rownames(train_rk), "All-orthologue centroid"),
       pnl = run_one(intersect(panel_genes, rownames(train_rk)), "Panel-gene centroid"))
}

val_rows <- list()
for (cc in cancers6) {
  pp <- if (cc %in% c("LUAD", "PRAD")) file.path(res_v1, paste0(cc, "_learned_gene_pairs.csv")) else file.path(base_dir, paste0(cc, "_learned_gene_pairs.csv"))
  panel <- fread(pp)
  classes <- sort(unique(c(panel$class_a, panel$class_b)))
  pgenes  <- unique(c(panel$gene_a, panel$gene_b))

  if (cc %in% c("LUAD", "PRAD")) {
    d <- lp_bundle[[cc]]
    sh <- intersect(rownames(d$human), rownames(d$mouse))
    tr_s <- d$human_meta[split == "train"]
    te_s <- d$human_meta[split == "holdout"]
    tr_rk <- rank_expression(d$human[sh, tr_s$sample, drop = FALSE])
    te_rk <- rank_expression(d$human[sh, te_s$sample, drop = FALSE])
    mo_rk <- rank_expression(d$mouse[sh, , drop = FALSE])
    tr_y  <- tr_s$class; te_y <- te_s$class; mo_meta <- d$mouse_meta
  } else {
    d <- if (cc == "HCC") load_hcc(project, map_file) else if (cc == "CRC") load_crc(project, pilot, map_file) else if (cc == "BRCA") load_brca(project, map_file, file.path(base_dir, "inputs")) else load_paad(project, map_file, file.path(base_dir, "inputs"))
    tr_rk <- rank_expression(d$train[[1L]]$expression)
    te_rk <- rank_expression(d$holdout)
    mo_rk <- rank_expression(d$mouse)
    tr_y  <- d$train[[1L]]$meta$class; te_y <- d$heldout_labels$class; mo_meta <- d$mouse_meta
  }

  # Locked gene-order holdout
  go_te <- votes(te_rk, panel, classes)
  go_pred <- predict_votes(go_te)
  go_acc <- round(100 * mean(go_pred == te_y), 2)
  go_auc <- round(median(sapply(classes, function(cl) class_auc(go_te[, cl], te_y == cl))), 4)

  # Negative control 1: 100 random gene-pair panels (same pair structure)
  sh_genes <- rownames(te_rk)
  n_pairs_tot <- nrow(panel)
  rand_panel_res <- sapply(1:100, function(b) {
    rp <- copy(panel)
    picked <- sample(sh_genes, 2L * n_pairs_tot, replace = TRUE)
    rp[, `:=`(gene_a = picked[1:n_pairs_tot], gene_b = picked[(n_pairs_tot + 1):(2 * n_pairs_tot)])]
    sc_r <- votes(te_rk, rp, classes)
    c(acc = 100 * mean(predict_votes(sc_r) == te_y),
      auc = median(sapply(classes, function(cl) class_auc(sc_r[, cl], te_y == cl))))
  })

  # Negative control 2: 100 permuted human subtype labels on locked scores
  perm_lbl_res <- sapply(1:100, function(b) {
    py <- sample(te_y)
    c(acc = 100 * mean(go_pred == py),
      auc = median(sapply(classes, function(cl) class_auc(go_te[, cl], py == cl))))
  })

  # Centroid methods
  ce <- centroid_eval(tr_rk, tr_y, te_rk, te_y, mo_rk, mo_meta, pgenes, classes)

  val_rows[[length(val_rows) + 1L]] <- data.table(
    cancer = cc, n_holdout = length(te_y), n_classes = length(classes), n_pairs = n_pairs_tot,
    gene_order_acc = go_acc, gene_order_auc = go_auc,
    all_orth_centroid_acc = ce$all$holdout_acc, all_orth_centroid_auc = ce$all$holdout_median_auc,
    panel_centroid_acc = ce$pnl$holdout_acc, panel_centroid_auc = ce$pnl$holdout_median_auc,
    neg_ctrl_rand_pairs_acc_med = round(median(rand_panel_res["acc", ]), 1),
    neg_ctrl_rand_pairs_auc_med = round(median(rand_panel_res["auc", ]), 3),
    neg_ctrl_perm_labels_acc_med = round(median(perm_lbl_res["acc", ]), 1),
    neg_ctrl_perm_labels_auc_med = round(median(perm_lbl_res["auc", ]), 3)
  )
}
val_dt <- rbindlist(val_rows)
print(val_dt)
fwrite(val_dt, file.path(res_v3, "Supplementary_Data_9_Classifier_Validation.csv"))

# Check MmCMS concordance on GSE218776 overlapping samples
mmcms <- fread(file.path(pilot, "crc/mmcms_c_mouse_predictions.csv"))[cohort == "GSE218776" & !is.na(prediction)]
crc_ms <- fread(file.path(base_dir, "CRC_mouse_sample_scores.csv"))[cohort == "GSE218776"]
mm_mrg <- merge(mmcms[, .(sample, mmcms_call = prediction)], crc_ms[, .(sample, go_call = candidate, CMS1, CMS2, CMS3, CMS4)], by = "sample")
cat("\n--- 4B. CRC GSE218776 CONCORDANCE: GENE-ORDER vs PUBLISHED MmCMS (n =", nrow(mm_mrg), ") ---\n")
print(table(GeneOrder = mm_mrg$go_call, MmCMS = mm_mrg$mmcms_call))
cat("Exact 4-class concordance:", sum(mm_mrg$go_call == mm_mrg$mmcms_call), "/", nrow(mm_mrg),
    sprintf("(%.1f%%)", 100 * mean(mm_mrg$go_call == mm_mrg$mmcms_call)),
    "| CMS4 binary concordance:", sum((mm_mrg$go_call == "CMS4") == (mm_mrg$mmcms_call == "CMS4")), "/", nrow(mm_mrg),
    sprintf("(%.1f%%)\n", 100 * mean((mm_mrg$go_call == "CMS4") == (mm_mrg$mmcms_call == "CMS4"))))

# ==============================================================================
# 5. GSE304115 CONFOUNDING CHECK TABLE (Issue 6)
# ==============================================================================
cat("\n=== 5. GSE304115 CONFOUNDING SENSITIVITY TABLE ===\n")
m_src <- fread(file.path(res_v2, "Supplementary_Data_5b_GSE304115_ModelLevel_SourceData.csv"))
conf_rows <- list()
for (arm in unique(m_src$treatment)) {
  sub <- m_src[treatment == arm]
  for (feat in c("base_CD8_Cytotoxic", "base_IFNg_AntigenPres", "base_CellCycle_Prolif", "base_Basal", "base_LumA")) {
    ct0 <- suppressWarnings(cor.test(sub[[feat]], sub$delta_os, method = "spearman"))
    # Partial controlling for unt_surv + base_CellCycle_Prolif (or unt_surv alone if feat is CellCycle)
    if (feat == "base_CellCycle_Prolif") {
      rx <- resid(lm(rank(sub[[feat]]) ~ rank(sub$unt_surv)))
      ry <- resid(lm(rank(sub$delta_os) ~ rank(sub$unt_surv)))
      cov_str <- "unt_surv"
    } else {
      rx <- resid(lm(rank(sub[[feat]]) ~ rank(sub$unt_surv) + rank(sub$base_CellCycle_Prolif)))
      ry <- resid(lm(rank(sub$delta_os) ~ rank(sub$unt_surv) + rank(sub$base_CellCycle_Prolif)))
      cov_str <- "unt_surv + base_CellCycle"
    }
    ctp <- cor.test(rx, ry)
    conf_rows[[length(conf_rows) + 1L]] <- data.table(
      treatment = arm, feature = feat, n_models = nrow(sub), covariates = cov_str,
      unadj_rho = round(as.numeric(ct0$estimate), 3), unadj_p = signif(ct0$p.value, 3),
      partial_r = round(as.numeric(ctp$estimate), 3), partial_p = signif(ctp$p.value, 3)
    )
  }
}
conf_dt <- rbindlist(conf_rows)
print(conf_dt[treatment == "Carboplatin + Paclitaxel" | unadj_p < 0.1])
fwrite(conf_dt, file.path(res_v3, "Supplementary_Data_5c_GSE304115_Confounding.csv"))

# ==============================================================================
# 6. HCC PTEN WITHIN-CLASS (FIG 5D) & GSE174074 EXACT INTERACTION (FIG 6D) (Issue 7)
# ==============================================================================
cat("\n=== 6. HCC PTEN WITHIN-CLASS & GSE174074 EXACT INTERACTION ===\n")
wg <- fread(file.path(base_dir, "manuscript/integration_2026-11-27/genotype_validation/mouse_wnt_by_group.csv"))
wg[, grp := fcase(
  grepl("Ctnnb1", model) & grepl("Pten|PTEN", model), "Ctnnb1 + Pten",
  grepl("Ctnnb1", model), "Ctnnb1, no Pten",
  default = "No Ctnnb1"
)]
wc_pten <- rbindlist(list(
  data.table(stratum = "All genetic liver groups", n = nrow(wg),
             rho = round(cor(wg$wnt_rank, wg$iC1, method="spearman"), 3),
             p = signif(suppressWarnings(cor.test(wg$wnt_rank, wg$iC1, method="spearman")$p.value), 3)),
  wg[, .(n = .N, rho = round(cor(wnt_rank, iC1, method="spearman"), 3),
         p = signif(suppressWarnings(cor.test(wnt_rank, iC1, method="spearman")$p.value), 3)), by = .(stratum = grp)],
  data.table(stratum = "All Ctnnb1+ (pooled across cohorts)", n = sum(grepl("Ctnnb1", wg$model)),
             rho = round(cor(wg[grepl("Ctnnb1", model)]$wnt_rank, wg[grepl("Ctnnb1", model)]$iC1, method="spearman"), 3),
             p = signif(suppressWarnings(cor.test(wg[grepl("Ctnnb1", model)]$wnt_rank, wg[grepl("Ctnnb1", model)]$iC1, method="spearman")$p.value), 3)),
  data.table(stratum = "GSE273806 Ctnnb1+ only", n = nrow(wg[cohort == "GSE273806" & grepl("Ctnnb1", model)]),
             rho = round(cor(wg[cohort == "GSE273806" & grepl("Ctnnb1", model)]$wnt_rank, wg[cohort == "GSE273806" & grepl("Ctnnb1", model)]$iC1, method="spearman"), 3),
             p = signif(suppressWarnings(cor.test(wg[cohort == "GSE273806" & grepl("Ctnnb1", model)]$wnt_rank, wg[cohort == "GSE273806" & grepl("Ctnnb1", model)]$iC1, method="spearman")$p.value), 3))
))
print(wc_pten)
fwrite(wc_pten, file.path(res_v3, "Supplementary_Data_10_HCC_Pten_WithinClass.csv"))

# ==============================================================================
# 7. COMPLETE GEO ACCESSION REGISTRY + HCC SENSITIVITY EXCLUDING GSE273806 (Issue 8)
# ==============================================================================
cat("\n=== 7. COMPLETE GEO ACCESSION AUDIT & HCC WITHOUT GSE273806 ===\n")
gse_core <- sort(unique(manifest[grepl("^GSE", cohort)]$cohort))
# Also pull all GSEs from Fig 6 compiled tables & Supp Fig 2/3
fig6_dir <- file.path(base_dir, "manuscript/genome_medicine/Integrated_HCC/data/compiled")
gse_fig6 <- sort(unique(c(
  fread(file.path(fig6_dir, "pairs_ic2.csv"))$cohort,
  fread(file.path(fig6_dir, "groups.csv"))$cohort,
  fread(file.path(fig6_dir, "repeated.csv"))$cohort
)))
gse_fig6 <- gse_fig6[grepl("^GSE", gse_fig6)]
gse_ext  <- c("GSE39582", "GSE307773", "GSE298580", "GSE76772", "GSE174074", "GSE246914", "GSE137407", "GSE67790")
all_gse  <- sort(unique(c(gse_core, gse_fig6, gse_ext)))
cat("Total unique GEO series across manuscript (n =", length(all_gse), "):\n")
cat(paste(all_gse, collapse = ", "), "\n")
fwrite(data.table(accession = all_gse, in_core = all_gse %chin% gse_core, in_fig6 = all_gse %chin% gse_fig6),
       file.path(res_v3, "Supplementary_Data_7b_All_GSE_Registry.csv"))

# HCC sensitivity excluding GSE273806 (56.9% of HCC samples)
hcc_no273 <- atlas[cancer == "HCC" & cohort != "GSE273806" & samples >= 3L]
cat("\nHCC top models EXCLUDING GSE273806 (remaining samples =", sum(unique(hcc_no273[, .(cohort, model, samples)])$samples), "):\n")
print(hcc_no273[order(subtype, -score), .SD[1:2], by = subtype][, .(subtype, cohort, model, samples, score = round(score, 1))])

# Sync all updated tables to nature_communications_2026-12-03_revised_36/supplementary_data/
for (fn in list.files(res_v3, pattern = "\\.csv$", full.names = TRUE)) {
  file.copy(fn, file.path(nc_supp, basename(fn)), overwrite = TRUE)
}
cat("\nALL V3 REVISED STATISTICAL ANALYSES COMPLETE & SYNCED TO supplementary_data/!\n")
