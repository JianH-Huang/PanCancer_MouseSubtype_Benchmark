#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
manuscript <- dirname(normalizePath(script))
atlas <- dirname(manuscript)
project <- normalizePath(file.path(atlas, "../../../../.."))
inputs <- file.path(atlas, "inputs")
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

locked <- function(cancer, expression, meta) {
  panel <- fread(file.path(atlas, paste0(cancer, "_learned_gene_pairs.csv")))
  class_summary <- fread(file.path(atlas, paste0(cancer, "_human_holdout_performance.csv")))
  classes <- sort(class_summary$subtype)
  genes <- unique(c(panel$gene_a, panel$gene_b))
  stopifnot(all(genes %chin% rownames(expression)), !anyDuplicated(meta$sample))
  measured <- expression[genes, meta$sample, drop = FALSE]
  stopifnot(all(is.finite(measured)))
  scores <- votes(measured, panel, classes)
  calls <- unname(predict_votes(scores))
  maximum <- apply(scores, 1L, max)
  margin <- maximum - apply(scores, 1L, function(z) sort(z, decreasing = TRUE)[2L])
  interval_floor <- class_summary$human_q25[match(calls, class_summary$subtype)]
  data.table(meta, as.data.table(scores), cancer = cancer, candidate = calls, maximum = maximum, margin = margin,
             human_q25 = interval_floor, at_or_above_q25 = calls != "Tie" & maximum >= interval_floor - 1e-9)
}

atlas_hcc <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
sample_sheet <- read_hcc_labels(project)
liver <- sample_sheet[type == "Normal" | sample %chin% atlas_hcc$sample,
                      .(sample, cohort = trimws(geo_accession), model = condition,
                        state = fifelse(type == "Normal", "Liver control", "Tumor"))]
stopifnot(liver[state == "Liver control", .N] == 77L, liver[state == "Tumor", .N] == nrow(atlas_hcc))
hcc_raw <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))[, liver$sample, drop = FALSE]
hcc <- symbol_matrix(hcc_raw, rownames(hcc_raw), orthologues(map_file, "external_gene_name"), "mouse")
hcc_scores <- locked("HCC", hcc, liver)
stopifnot(identical(hcc_scores$candidate[match(atlas_hcc$sample, hcc_scores$sample)], atlas_hcc$candidate))

meta <- read_series_fields(file.path(inputs, "GSE290898_series_matrix.txt.gz"),
                           c("geo_accession", "title", "description"),
                           c(description = "Column in normCounts_Pancreata_KPC_Controls.txt: "))
meta[, state := fcase(startsWith(title, "Control Pancreas"), "Pancreas control",
                      grepl(", early PDAC,", title, fixed = TRUE), "Remodeling or preinvasive",
                      grepl(", grade [234],", title), "Invasive tumor", default = NA_character_)]
stopifnot(!anyNA(meta$state), identical(as.integer(table(meta$state)), c(16L, 11L, 8L)))
meta[, column := sub("^.*: ", "", description)]
path <- file.path(inputs, "GSE290898_normCounts_Pancreata_KPC_Controls.txt.gz")
counts <- fread(cmd = paste("gzip -dc", shQuote(path)), select = c("ENSMUSG", meta$column))
matrix <- as.matrix(counts[, -1L])
colnames(matrix) <- meta$geo_accession
ids <- sub("\\.[0-9]+$", "", counts$ENSMUSG)
stopifnot(!anyDuplicated(ids), all(is.finite(matrix)))
pancreas <- symbol_matrix(matrix, ids, orthologues(map_file, "ensembl_gene_id"), "mouse")
paad_scores <- locked("PAAD", pancreas, meta[, .(sample = geo_accession, cohort = "GSE290898", model = title, state)])
original_paad <- fread(file.path(atlas, "PAAD_mouse_sample_scores.csv"))[cohort == "GSE290898"]
stopifnot(identical(paad_scores$candidate[match(original_paad$sample, paad_scores$sample)], original_paad$candidate))

data <- rbindlist(list(hcc_scores, paad_scores), use.names = TRUE, fill = TRUE)
overall <- data[, .(n = .N, first_assigned = sum(candidate != "Tie"), reaches_human_q25 = sum(at_or_above_q25),
                    median_top_score = median(maximum)), by = .(cancer, state)]
by_candidate <- data[, .(n = .N, reaches_human_q25 = sum(at_or_above_q25)), by = .(cancer, state, candidate)]
shared_cohorts <- hcc_scores[, .(states = uniqueN(state)), by = cohort][states == 2L, cohort]
within_cohort <- hcc_scores[cohort %chin% shared_cohorts,
                            .(n = .N, n_iC2_at_q25 = sum(candidate == "iC2" & at_or_above_q25),
                              median_iC2 = median(iC2)), by = .(cohort, state)]
setorder(within_cohort, cohort, state)
pathology_auc <- function(maximum, margin, tumor) {
  list(n_tumor = sum(tumor), n_comparator = sum(!tumor),
       auc_maximum = class_auc(maximum, tumor), auc_margin = class_auc(margin, tumor))
}
auc_hcc <- hcc_scores[cohort %chin% shared_cohorts, pathology_auc(maximum, margin, state == "Tumor"), by = cohort]
auc_hcc[, `:=`(cancer = "HCC", comparator = "Liver control")]
auc_paad <- rbindlist(lapply(c("Pancreas control", "Remodeling or preinvasive"), function(other) {
  x <- paad_scores[state %chin% c("Invasive tumor", other)]
  x[, c(list(cancer = "PAAD", comparator = other), pathology_auc(maximum, margin, state == "Invasive tumor")),
    by = cohort]
}))
out <- file.path(manuscript, "model_validation")
dir.create(out, showWarnings = FALSE)
fwrite(data, file.path(out, "mouse_tissue_control_scores.csv"))
fwrite(overall, file.path(out, "mouse_tissue_control_summary.csv"))
fwrite(by_candidate, file.path(out, "mouse_tissue_control_by_candidate.csv"))
fwrite(within_cohort, file.path(out, "mouse_tissue_control_shared_hcc_cohorts.csv"))
fwrite(rbindlist(list(auc_hcc, auc_paad), use.names = TRUE), file.path(out, "mouse_tissue_control_pathology_auc.csv"))
print(overall)
print(by_candidate)
