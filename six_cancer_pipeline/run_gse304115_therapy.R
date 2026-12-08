#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_dir  <- file.path(exp_dir, "results")
project  <- normalizePath(file.path(base_dir, "../../../../.."))
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "gene_order_scores.R"))
source(file.path(base_dir, "fit_gene_order.R"))

map_sym <- orthologues(map_file, "external_gene_name")

# 1. Parse all 309 samples of GSE304115 metadata
parse_gse304115_meta <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  get_vals <- function(prefix) {
    hit <- grep(paste0("^", prefix, "\t"), lines, value = TRUE)
    lapply(hit, function(h) gsub("^\"|\"$", "", strsplit(h, "\t")[[1L]][-1L]))
  }
  gsm   <- get_vals("!Sample_geo_accession")[[1L]]
  title <- get_vals("!Sample_title")[[1L]]
  chars <- get_vals("!Sample_characteristics_ch1")
  dt <- data.table(gsm = gsm, title = title)
  for (ch in chars) {
    key <- sub(": .*$", "", ch[1L])
    val <- sub("^[^:]+: ", "", ch)
    dt[[key]] <- val
  }
  # Extract CP-xxxx ID from title to match expression columns
  dt[, cp_id := sub("^.*,\\s*", "", title)]
  dt
}

m1 <- parse_gse304115_meta(file.path(base_dir, "inputs/GSE304115-GPL17021_series_matrix.txt.gz"))
m2 <- parse_gse304115_meta(file.path(base_dir, "inputs/GSE304115-GPL24247_series_matrix.txt.gz"))
meta <- rbindlist(list(m1, m2), fill = TRUE)
meta[, median_surv := suppressWarnings(as.numeric(median_survival_time_days))]
setnames(meta, "tumor model", "model")

# 2. Read expression matrix & map to 1:1 human orthologues
expr_dt <- fread(file.path(base_dir, "inputs/GSE304115_salmon_quant_raw_all_samples.txt.gz"))
genes <- expr_dt[[1L]]
cols  <- colnames(expr_dt)[-1L]
col_cp <- sub("^.*_(CP-[0-9]+.*)$", "\\1", cols)
# Match meta$cp_id to cols
idx <- match(meta$cp_id, col_cp)
cat("GSE304115 matched samples:", sum(!is.na(idx)), "/", nrow(meta), "\n")
meta[, col_name := cols[idx]]
meta <- meta[!is.na(col_name)]

mat <- as.matrix(expr_dt[, meta$col_name, with = FALSE])
storage.mode(mat) <- "double"
colnames(mat) <- meta$gsm
hmat <- symbol_matrix(mat, genes, map_sym, "mouse")
cat("GSE304115 orthologue matrix:", nrow(hmat), "x", ncol(hmat), "\n")

# 3. Score with locked BRCA PAM50 gene-order panel
panel <- fread(file.path(base_dir, "BRCA_learned_gene_pairs.csv"))
classes <- sort(unique(c(panel$class_a, panel$class_b)))
avail_panel <- panel[gene_a %chin% rownames(hmat) & gene_b %chin% rownames(hmat)]
cat("BRCA pairs available in GSE304115:", nrow(avail_panel), "/", nrow(panel), "\n")
ranks <- rank_expression(hmat)
pam_scores <- votes(ranks, avail_panel, classes)

# 4. Compute 5 conserved human-mouse TME & pathway programmes (rank-normalized mean percentile 0-100)
tme_sigs <- list(
  CD8_Cytotoxic = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7", "IFNG", "TBX21", "EOMES", "CXCR3", "CD3D", "CD3E"),
  IFNg_AntigenPres = c("STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1", "TAP1", "TAP2", "B2M", "PSMB8", "PSMB9", "CIITA"),
  Macrophage_Myeloid = c("CD68", "CSF1R", "CD163", "MRC1", "ITGAM", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCGR3A", "MARCO"),
  CAF_TGFb_Stroma = c("FAP", "COL1A1", "COL1A2", "COL3A1", "POSTN", "FN1", "ACTA2", "PDGFRB", "TGFB1", "LOX", "MMP2", "TAGLN"),
  CellCycle_Prolif = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BIRC5", "AURKA", "AURKB", "PCNA", "MCM2", "UBE2C", "NUSAP1")
)
tme_scores <- sapply(tme_sigs, function(gs) {
  g <- intersect(gs, rownames(ranks))
  100 * colMeans(ranks[g, , drop = FALSE])
})

samp_df <- cbind(meta[, .(gsm, model, treatment, median_surv)], as.data.table(pam_scores), as.data.table(tme_scores))
samp_df[, pam50_call := predict_votes(pam_scores)]
fwrite(samp_df, file.path(res_dir, "GSE304115_all309_scores.csv"))

# 5. Model-level baseline (Untreated) vs Treatment survival benefit
score_cols <- c(classes, names(tme_sigs))
by_mt <- samp_df[, c(list(n = .N, median_surv = median(median_surv, na.rm = TRUE)),
                     lapply(.SD, median)), by = .(model, treatment), .SDcols = score_cols]
fwrite(by_mt, file.path(res_dir, "GSE304115_model_by_treatment.csv"))

unt <- by_mt[treatment == "Untreated"]
setnames(unt, c("median_surv", score_cols), c("unt_surv", paste0("base_", score_cols)))
trt_arms <- c("anti-PD1 + anti-CTLA4", "Carboplatin + Paclitaxel", "Trametinib", "Erlotinib")

corr_rows <- list()
for (arm in trt_arms) {
  sub <- merge(by_mt[treatment == arm], unt[, c("model", "unt_surv", paste0("base_", score_cols)), with = FALSE], by = "model")
  sub <- sub[is.finite(median_surv) & is.finite(unt_surv)]
  sub[, delta_surv := median_surv - unt_surv]
  sub[, surv_ratio := median_surv / unt_surv]
  sub[, log2_surv_fc := log2(surv_ratio)]
  cat("\n=== GSE304115 Therapy:", arm, "(n models with matched Untreated OS =", nrow(sub), ") ===\n")
  for (sc in score_cols) {
    # Correlation with baseline score
    ct_b <- suppressWarnings(cor.test(sub[[paste0("base_", sc)]], sub$delta_surv, method = "spearman"))
    ct_bf <- suppressWarnings(cor.test(sub[[paste0("base_", sc)]], sub$log2_surv_fc, method = "spearman"))
    # Correlation with on-treatment score
    ct_t <- suppressWarnings(cor.test(sub[[sc]], sub$delta_surv, method = "spearman"))
    # Paired shift (on-treatment minus untreated)
    delta_sc <- sub[[sc]] - sub[[paste0("base_", sc)]]
    wt <- suppressWarnings(wilcox.test(sub[[sc]], sub[[paste0("base_", sc)]], paired = TRUE))
    corr_rows[[length(corr_rows) + 1L]] <- data.table(
      treatment = arm, feature = sc, n_models = nrow(sub),
      base_rho_deltaOS = as.numeric(ct_b$estimate), base_p_deltaOS = ct_b$p.value,
      base_rho_log2FC = as.numeric(ct_bf$estimate), base_p_log2FC = ct_bf$p.value,
      ontrt_rho_deltaOS = as.numeric(ct_t$estimate), ontrt_p_deltaOS = ct_t$p.value,
      median_shift = median(delta_sc), shift_p = wt$p.value
    )
  }
}
corr_dt <- rbindlist(corr_rows)
fwrite(corr_dt, file.path(res_dir, "GSE304115_therapy_biomarker_correlations.csv"))
cat("\n=== TOP THERAPEUTIC BIOMARKER ASSOCIATIONS (|rho| >= 0.45 or p < 0.05) ===\n")
print(corr_dt[abs(base_rho_deltaOS) >= 0.45 | base_p_deltaOS < 0.05 | ontrt_p_deltaOS < 0.05 | shift_p < 0.01][order(treatment, base_p_deltaOS)])
