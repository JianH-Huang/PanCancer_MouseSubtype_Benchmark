#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_dir  <- file.path(exp_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

project  <- normalizePath(file.path(base_dir, "../../../../.."))
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "gene_order_scores.R"))
source(file.path(base_dir, "fit_gene_order.R"))

map_sym <- orthologues(map_file, "external_gene_name")
map_ens <- orthologues(map_file, "ensembl_gene_id")

# Helper: read TCGA cBioPortal RSEM matrix -> human gene symbols in 1:1 orthologue space
read_tcga_rsem <- function(rsem_path, sample_ids, valid_symbols) {
  dt <- fread(rsem_path)
  genes <- dt[[1L]]
  keep_cols <- intersect(sample_ids, colnames(dt))
  mat <- as.matrix(dt[, ..keep_cols])
  storage.mode(mat) <- "double"
  good <- !is.na(genes) & nzchar(genes) & genes %chin% valid_symbols & apply(mat, 1L, function(v) all(is.finite(v)))
  mat <- mat[good, , drop = FALSE]
  genes <- genes[good]
  if (anyDuplicated(genes)) {
    rs <- rowsum(mat, genes)
    mat <- rs / as.numeric(table(genes)[rownames(rs)])
  } else {
    rownames(mat) <- genes
  }
  mat
}

# Helper: collapse duplicate symbols by mean
to_human_matrix <- function(mat, keys, map_dt, source_col) {
  storage.mode(mat) <- "double"
  ok <- apply(mat, 1L, function(v) all(is.finite(v)))
  mat <- mat[ok, , drop = FALSE]
  keys <- keys[ok]
  symbol_matrix(mat, keys, map_dt, source_col)
}

# ==============================================================================
# 1. LOAD LUAD (TCGA Nature 2014 + 4 in-vivo Mouse GEMM cohorts)
# ==============================================================================
cat("\n================ LOADING LUAD ================\n")
luad_sub <- fread(file.path(exp_dir, "human/tcga_luad_published_subtypes.csv"))
luad_sub <- luad_sub[expression_subtype %chin% c("TRU", "prox.-inflam", "prox.-prolif.")]
luad_sub[, pat12 := substr(patient, 1L, 12L)]

luad_rsem_path <- file.path(exp_dir, "human/luad_tcga_pub/data_mrna_seq_v2_rsem.txt")
luad_hdr <- names(fread(luad_rsem_path, nrows = 0L))[-(1:2)]
luad_sub[, sample := luad_hdr[match(pat12, substr(luad_hdr, 1L, 12L))]]
luad_sub <- luad_sub[!is.na(sample)]
luad_sub[, class := fcase(
  expression_subtype == "TRU", "TRU",
  expression_subtype == "prox.-inflam", "Prox_Inflam",
  expression_subtype == "prox.-prolif.", "Prox_Prolif"
)]
luad_meta <- luad_sub[, .(patient = pat12, sample, class)]
luad_meta <- split_patients(luad_meta, seed = 51423)
luad_h <- read_tcga_rsem(luad_rsem_path, luad_meta$sample, map_sym$symbol)
cat("TCGA-LUAD human matrix:", nrow(luad_h), "x", ncol(luad_h), "\n")

# Mouse LUAD 1: GSE193895 (Normal lung + KK + KL + KKL)
dt193 <- fread(file.path(exp_dir, "mouse/luad/GSE193895_Tumor_KrasModel_GEMMs_RNAseq_GenewiseCounts.txt.gz"))
ens193 <- sub("\\.[0-9]+$", "", dt193$GeneID)
s193 <- setdiff(colnames(dt193), c("GeneID", "Length"))
m193 <- to_human_matrix(as.matrix(dt193[, ..s193]), ens193, map_ens, "mouse")
colnames(m193) <- paste0("GSE193895_", s193)
meta193 <- data.table(
  sample = colnames(m193),
  cohort = "GSE193895",
  model = fcase(
    grepl("^norm_", s193), "Normal_Lung",
    grepl("^KKL_", s193),  "Kras;Keap1;Lkb1",
    grepl("^KK_", s193),   "Kras;Keap1",
    grepl("^KL_", s193),   "Kras;Lkb1",
    default = "Other"
  ),
  site = fifelse(grepl("^norm_", s193), "Normal lung tissue", "Primary lung tumor"),
  model_type = fifelse(grepl("^norm_", s193), "Tissue control", "GEMM")
)

# Mouse LUAD 2: GSE164758 (Kras, KP, KL, KPL untreated primary tumours)
dt164 <- fread(file.path(exp_dir, "mouse/luad/GSE164758_primary_tumors_fpkm.txt.gz"))
sym164 <- sub("\\|.*$", "", dt164[["Annotation/Divergence"]])
s164 <- colnames(dt164)[9:ncol(dt164)]
clean164 <- sub("Aligned\\.out\\.sam FPKM$", "", s164)
m164 <- to_human_matrix(as.matrix(dt164[, ..s164]), sym164, map_sym, "mouse")
colnames(m164) <- paste0("GSE164758_", clean164)
meta164 <- data.table(
  sample = colnames(m164),
  cohort = "GSE164758",
  model = fcase(
    grepl("^Kras", clean164), "Kras",
    grepl("^KPL",  clean164), "Kras;Lkb1;Trp53",
    grepl("^KP",   clean164), "Kras;Trp53",
    grepl("^KL",   clean164), "Kras;Lkb1",
    default = "Other"
  ),
  site = "Primary lung tumor",
  model_type = "GEMM"
)

# Mouse LUAD 3: GSE84447 (Normal lung, KT/KPT hyperplasia, KPT primary non-met & met, metastases)
raw84 <- fread(file.path(exp_dir, "mouse/luad/GSE84447_clean.tsv"), header = FALSE, skip = 1L)
snames84 <- as.character(unlist(raw84[1L, -1L]))
stypes84 <- as.character(unlist(raw84[2L, -1L]))
dt84 <- raw84[-(1:2), ]
ens84 <- sub("\\|.*$", "", dt84[[1L]])
mat84 <- apply(as.matrix(dt84[, -1L]), 2L, as.numeric)
colnames(mat84) <- paste0("GSE84447_", snames84)
m84 <- to_human_matrix(mat84, ens84, map_ens, "mouse")
meta84 <- data.table(
  sample = colnames(m84),
  cohort = "GSE84447",
  model = fcase(
    stypes84 == "Normal Lung", "Normal_Lung",
    stypes84 == "KT",          "Kras_Hyperplasia",
    stypes84 == "KPT-E",       "Kras;Trp53_Hyperplasia",
    stypes84 == "TnonMet",     "Kras;Trp53 (TnonMet)",
    stypes84 == "TMet",        "Kras;Trp53 (TMet)",
    default = paste0("Kras;Trp53 (", stypes84, ")")
  ),
  site = fcase(
    stypes84 == "Normal Lung", "Normal lung tissue",
    stypes84 %chin% c("TnonMet", "TMet"), "Primary lung tumor",
    stypes84 %chin% c("KT", "KPT-E"), "Hyperplasia",
    default = "Metastasis"
  ),
  model_type = fifelse(stypes84 == "Normal Lung", "Tissue control", "GEMM")
)

# Mouse LUAD 4: GSE293599 EGFR-RP GEMM primary lung tumours (EGFR ON vs OFF)
dt293 <- fread(file.path(exp_dir, "mouse/luad/GSE293599_EGFR_RP_GEMM_raw_counts.txt.gz"))
s293 <- colnames(dt293)[2:18]
m293 <- to_human_matrix(as.matrix(dt293[, ..s293]), dt293$gene_id, map_ens, "mouse")
colnames(m293) <- paste0("GSE293599_", s293)
meta293 <- data.table(
  sample = colnames(m293),
  cohort = "GSE293599",
  model = fcase(
    grepl("^CDP_", s293), "EGFR_L858R;Rb1;Trp53 (EGFR_ON)",
    grepl("^CDN_", s293), "EGFR_L858R;Rb1;Trp53 (EGFR_OFF)",
    grepl("^EDP_", s293), "EGFR_L858R;Eed;Rb1;Trp53 (EGFR_ON)",
    grepl("^EDN_", s293), "EGFR_L858R;Eed;Rb1;Trp53 (EGFR_OFF)",
    default = "Other"
  ),
  site = fifelse(grepl("^(CDP|EDP)_", s293), "Primary lung tumor", "EGFR-off regressed/transformed tumor"),
  model_type = "GEMM"
)

luad_shared <- Reduce(intersect, list(rownames(luad_h), rownames(m193), rownames(m164), rownames(m84), rownames(m293)))
cat("LUAD shared 1:1 orthologues:", length(luad_shared), "\n")
luad_mouse <- cbind(m193[luad_shared, , drop=FALSE], m164[luad_shared, , drop=FALSE],
                    m84[luad_shared, , drop=FALSE],  m293[luad_shared, , drop=FALSE])
luad_mouse_meta <- rbindlist(list(meta193, meta164, meta84, meta293))

# Fit & score LUAD
run_benchmark <- function(cancer_name, human_mat, human_meta, mouse_mat, mouse_meta, extra_human_normal = NULL) {
  shared <- intersect(rownames(human_mat), rownames(mouse_mat))
  if (!is.null(extra_human_normal)) shared <- intersect(shared, rownames(extra_human_normal))
  shared <- sort(shared)
  human_mat <- human_mat[shared, , drop = FALSE]
  mouse_mat <- mouse_mat[shared, mouse_meta$sample, drop = FALSE]

  fit_meta  <- human_meta[split == "train"]
  held_meta <- human_meta[split == "holdout"]
  classes   <- sort(unique(human_meta$class))

  training <- list(discovery = list(ranks = rank_expression(human_mat[, fit_meta$sample, drop = FALSE]), meta = fit_meta))
  panel <- rbindlist(lapply(combn(classes, 2L, simplify = FALSE), function(cc) find_pairs(training, cc)))

  val_scores <- votes(rank_expression(human_mat[, held_meta$sample, drop = FALSE]), panel, classes)
  human_df <- cbind(held_meta[, .(sample, reference = class)], as.data.table(val_scores))
  human_df[, candidate := predict_votes(val_scores)]

  diag_df <- rbindlist(lapply(classes, function(lbl) {
    cases <- human_df$reference == lbl
    data.table(
      cancer = cancer_name, subtype = lbl, patients = sum(cases),
      correct = sum(human_df$candidate[cases] == lbl),
      accuracy = mean(human_df$candidate[cases] == lbl),
      auc = class_auc(human_df[[lbl]], cases),
      human_median = median(human_df[[lbl]][cases]),
      human_q25 = quantile(human_df[[lbl]][cases], 0.25),
      human_q75 = quantile(human_df[[lbl]][cases], 0.75)
    )
  }))

  # Also score ALL human samples (for downstream TME / survival / paradox analyses)
  all_h_scores <- votes(rank_expression(human_mat[, human_meta$sample, drop = FALSE]), panel, classes)
  all_h_df <- cbind(human_meta[, .(patient, sample, reference = class, split)], as.data.table(all_h_scores))
  all_h_df[, candidate := predict_votes(all_h_scores)]

  # Score mouse samples
  m_scores <- votes(rank_expression(mouse_mat), panel, classes)
  m_df <- cbind(mouse_meta, as.data.table(m_scores))
  m_df[, candidate := predict_votes(m_scores)]

  long <- melt(m_df, measure.vars = classes, variable.name = "subtype", value.name = "score", variable.factor = FALSE)
  atlas <- long[, .(
    samples = .N, score = median(score), q25 = quantile(score, 0.25), q75 = quantile(score, 0.75),
    first = sum(candidate == subtype), tied = sum(candidate == "Tie")
  ), by = .(cohort, model, site, model_type, subtype)]
  atlas <- merge(atlas, diag_df[, .(subtype, human_median, human_q25, human_q75)], by = "subtype")
  atlas[, rank_for_subtype := frank(-round(score, 8L), ties.method = "min"), by = .(site, subtype)]
  atlas[, rank_within_model := frank(-round(score, 8L), ties.method = "min"), by = .(cohort, model, site, model_type)]
  atlas[, cancer := cancer_name]
  setorder(atlas, site, subtype, rank_for_subtype, cohort, model)

  fwrite(panel,    file.path(res_dir, paste0(cancer_name, "_learned_gene_pairs.csv")))
  fwrite(diag_df,  file.path(res_dir, paste0(cancer_name, "_human_holdout_performance.csv")))
  fwrite(human_df, file.path(res_dir, paste0(cancer_name, "_human_holdout_scores.csv")))
  fwrite(all_h_df, file.path(res_dir, paste0(cancer_name, "_human_all_scores.csv")))
  fwrite(m_df,     file.path(res_dir, paste0(cancer_name, "_mouse_sample_scores.csv")))
  fwrite(atlas,    file.path(res_dir, paste0(cancer_name, "_model_by_subtype.csv")))

  if (!is.null(extra_human_normal)) {
    hn_scores <- votes(rank_expression(extra_human_normal[shared, , drop = FALSE]), panel, classes)
    hn_df <- cbind(data.table(sample = colnames(extra_human_normal)), as.data.table(hn_scores))
    hn_df[, candidate := predict_votes(hn_scores)]
    fwrite(hn_df, file.path(res_dir, paste0(cancer_name, "_human_normal_scores.csv")))
    cat("\n", cancer_name, "Human Normal Medians:\n")
    print(apply(hn_scores, 2L, median))
  }

  cat("\n---", cancer_name, "Human 30% Holdout Performance ---\n")
  print(diag_df)
  cat("Overall holdout accuracy:", round(100 * mean(human_df$candidate == human_df$reference), 1), "%\n")
  cat("\n---", cancer_name, "Top Mouse Primary Models & Normal Organ Controls ---\n")
  print(atlas[grepl("Primary|Normal", site), .(site, subtype, cohort, model, samples, score = round(score, 1), human_median = round(human_median, 1), human_q25 = round(human_q25, 1), first)])
  invisible(list(diag = diag_df, atlas = atlas, panel = panel))
}

res_luad <- run_benchmark("LUAD", luad_h[luad_shared, ], luad_meta, luad_mouse, luad_mouse_meta)

# ==============================================================================
# 2. LOAD PRAD (TCGA Cell 2015 + 43 Human Normals + 5 in-vivo Mouse GEMM cohorts)
# ==============================================================================
cat("\n================ LOADING PRAD ================\n")
prad_sub <- fread(file.path(exp_dir, "human/tcga_prad_published_subtypes.csv"))
prad_sub <- prad_sub[mRNA_cluster %in% 1:3]
prad_sub[, samp15 := substr(sample, 1L, 15L)]
prad_sub[, pat12  := substr(patient, 1L, 12L)]

prad_rsem_path <- file.path(exp_dir, "human/prad_tcga_pub/data_mrna_seq_v2_rsem.txt")
prad_hdr <- names(fread(prad_rsem_path, nrows = 0L))[-(1:2)]
prad_sub <- prad_sub[samp15 %chin% prad_hdr]
prad_sub[, class := paste0("mRNA", mRNA_cluster)]
prad_meta <- prad_sub[, .(patient = pat12, sample = samp15, class)]
prad_meta <- split_patients(prad_meta, seed = 51423)
prad_h <- read_tcga_rsem(prad_rsem_path, prad_meta$sample, map_sym$symbol)

prad_norm_path <- file.path(exp_dir, "human/prad_tcga_pub/normals/data_RNA_Seq_v2_expression_median_normals.txt")
prad_nhdr <- names(fread(prad_norm_path, nrows = 0L))[-(1:2)]
prad_hnorm <- read_tcga_rsem(prad_norm_path, prad_nhdr, map_sym$symbol)
cat("TCGA-PRAD human tumour matrix:", nrow(prad_h), "x", ncol(prad_h), "| normals:", ncol(prad_hnorm), "\n")

# Mouse PRAD 1: GSE90891 (Goodrich Science 2017: WT, Pten-/-, Pten;Rb1, Pten;Rb1;Trp53)
dt90 <- fread(file.path(exp_dir, "mouse/prad/GSE90891_RawCounts.csv.gz"))
s90 <- colnames(dt90)[-1L]
m90 <- to_human_matrix(as.matrix(dt90[, ..s90]), dt90[[1L]], map_sym, "mouse")
colnames(m90) <- paste0("GSE90891_", s90)
# Parse exact GEO metadata for GSE90891
parse_geo_meta <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  get_row <- function(prefix) {
    hit <- grep(paste0("^", prefix, "\t"), lines, value = TRUE)
    if (!length(hit)) return(NULL)
    lapply(hit, function(h) gsub("^\"|\"$", "", strsplit(h, "\t")[[1L]][-1L]))
  }
  titles <- get_row("!Sample_title")[[1L]]
  chars  <- get_row("!Sample_characteristics_ch1")
  dt <- data.table(title = titles)
  for (i in seq_along(chars)) dt[[paste0("c", i)]] <- chars[[i]]
  dt
}
gm90 <- parse_geo_meta(file.path(exp_dir, "mouse/meta_audit/GSE90891_series_matrix.txt.gz"))
# Note minor typo WT_PRO1 vs WT_PR01 in raw counts header
gm90[, colkey := gsub("WT_PRO", "WT_PR0", title)]
idx90 <- match(s90, gm90$colkey)
stopifnot(!anyNA(idx90))
meta90 <- data.table(
  sample = colnames(m90),
  cohort = "GSE90891",
  model = fcase(
    grepl("Wild Type", gm90$c1[idx90]), "Normal_Prostate",
    grepl("Trp53", gm90$c1[idx90]),     "Pten;Rb1;Trp53 (TKO)",
    grepl("Rb1", gm90$c1[idx90]),       "Pten;Rb1 (DKO)",
    default = "Pten (SKO)"
  ),
  site = fcase(
    grepl("Normal", gm90$c3[idx90]), "Normal prostate tissue",
    grepl("Castrate", gm90$c3[idx90]), "Castrate-recurrent primary tumor",
    grepl("Metastasis", gm90$c3[idx90]), "Metastasis",
    default = "Primary prostate tumor"
  ),
  model_type = fifelse(grepl("Wild Type", gm90$c1[idx90]), "Tissue control", "GEMM")
)

# Mouse PRAD 2: GSE287166 (WT FVB Anterior/Ventral, Hoxb13-MYC, Hoxb13-Pten, BMPC PIN/Primary/Met)
dt287 <- fread(file.path(exp_dir, "mouse/prad/GSE287166_NormalizedCounts.csv.gz"))
s287 <- colnames(dt287)[-1L]
m287 <- to_human_matrix(as.matrix(dt287[, ..s287]), dt287[[1L]], map_sym, "mouse")
colnames(m287) <- paste0("GSE287166_", s287)
meta287 <- data.table(
  sample = colnames(m287),
  cohort = "GSE287166",
  model = fcase(
    grepl("^FVB", s287),        "Normal_Prostate",
    grepl("^MYC", s287),        "Hoxb13-MYC",
    grepl("^PTEN", s287),       "Hoxb13-Cre;Pten",
    grepl("^BMPC12wPIN", s287), "MYC;Pten (BMPC_PIN)",
    grepl("^BMPC_Pri", s287),   "MYC;Pten (BMPC)",
    grepl("^BMPC_Met", s287),   "MYC;Pten (BMPC_Met)",
    default = "Other"
  ),
  site = fcase(
    grepl("^FVB", s287),        "Normal prostate tissue",
    grepl("^BMPC12wPIN", s287), "Pre-invasive PIN",
    grepl("^BMPC_Met", s287),   "Metastasis",
    default = "Primary prostate tumor"
  ),
  model_type = fifelse(grepl("^FVB", s287), "Tissue control", "GEMM")
)

# Mouse PRAD 3: GSE271053 (NP, NPp53, NPp53-NE)
dt271_raw <- read.table(gzfile(file.path(exp_dir, "mouse/prad/GSE271053_raw_counts.txt.gz")), header = TRUE, check.names = FALSE)
m271 <- to_human_matrix(as.matrix(dt271_raw), rownames(dt271_raw), map_sym, "mouse")
s271 <- colnames(m271)
colnames(m271) <- paste0("GSE271053_", s271)
gm271 <- parse_geo_meta(file.path(exp_dir, "mouse/meta_audit/GSE271053_series_matrix.txt.gz"))
idx271 <- match(s271, gm271$title)
stopifnot(!anyNA(idx271))
g271 <- sub("^genotype: ", "", gm271$c2[idx271])
meta271 <- data.table(
  sample = colnames(m271),
  cohort = "GSE271053",
  model = fcase(
    grepl("^NPSBT2", g271),            "Nkx3.1;Pten (NP)",
    grepl("NPp53SBT2\\(\\+\\)-NE", g271), "Nkx3.1;Pten;Trp53 (NEPC)",
    default = "Nkx3.1;Pten;Trp53 (NPp53)"
  ),
  site = "Primary prostate tumor",
  model_type = "GEMM"
)

# Mouse PRAD 4: GSE252976 (WT Normal prostate, Pten;Trp53 KO, Pten;Trp53;Kmt9a KO)
dt25 <- fread(file.path(exp_dir, "mouse/prad/GSE252976_clean.tsv"))
s25 <- colnames(dt25)[3:ncol(dt25)]
m25 <- to_human_matrix(as.matrix(dt25[, ..s25]), dt25$SYMBOL, map_sym, "mouse")
colnames(m25) <- paste0("GSE252976_", s25)
meta25 <- data.table(
  sample = colnames(m25),
  cohort = "GSE252976",
  model = fcase(
    grepl("^WT_", s25),  "Normal_Prostate",
    grepl("^2xKO_", s25),"Pten;Trp53",
    grepl("^3xKO_", s25),"Pten;Trp53;Kmt9a",
    default = "Other"
  ),
  site = fifelse(grepl("^WT_", s25), "Normal prostate tissue", "Primary prostate tumor"),
  model_type = fifelse(grepl("^WT_", s25), "Tissue control", "GEMM")
)

# Mouse PRAD 5: GSE289099 (Probasin-rtTA;tetO-ERG;Pten+/- DOX_On [cols 1-4] vs DOX_Off [cols 5-8])
dt289 <- fread(file.path(exp_dir, "mouse/prad/GSE289099_RPKM.tsv.gz"), header = FALSE)
s289 <- c("ERG_ON_1", "ERG_ON_2", "ERG_ON_3", "ERG_ON_4", "ERG_OFF_1", "ERG_OFF_2", "ERG_OFF_3", "ERG_OFF_4")
mat289 <- as.matrix(dt289[, 6:13])
colnames(mat289) <- paste0("GSE289099_", s289)
m289 <- to_human_matrix(mat289, dt289[[4L]], map_sym, "mouse")
meta289 <- data.table(
  sample = colnames(m289),
  cohort = "GSE289099",
  model = c(rep("ERG_ON;Pten+/-", 4L), rep("ERG_OFF;Pten+/-", 4L)),
  site = "Primary prostate tumor",
  model_type = "GEMM"
)

prad_shared <- Reduce(intersect, list(rownames(prad_h), rownames(prad_hnorm), rownames(m90), rownames(m287), rownames(m271), rownames(m25), rownames(m289)))
cat("PRAD shared 1:1 orthologues:", length(prad_shared), "\n")
prad_mouse <- cbind(m90[prad_shared, , drop=FALSE], m287[prad_shared, , drop=FALSE],
                    m271[prad_shared, , drop=FALSE], m25[prad_shared, , drop=FALSE],
                    m289[prad_shared, , drop=FALSE])
prad_mouse_meta <- rbindlist(list(meta90, meta287, meta271, meta25, meta289))

res_prad <- run_benchmark("PRAD", prad_h[prad_shared, ], prad_meta, prad_mouse, prad_mouse_meta, extra_human_normal = prad_hnorm)

# Save combined normalized human & mouse matrices for Module 4 (TME conservation)
saveRDS(list(
  LUAD = list(human = luad_h[luad_shared, ], human_meta = luad_meta, mouse = luad_mouse, mouse_meta = luad_mouse_meta),
  PRAD = list(human = prad_h[prad_shared, ], human_meta = prad_meta, human_normal = prad_hnorm[prad_shared, ],
              mouse = prad_mouse, mouse_meta = prad_mouse_meta)
), file.path(res_dir, "luad_prad_expression_bundle.rds"))

cat("\nDONE: LUAD & PRAD gene-order benchmarks completed successfully!\n")
