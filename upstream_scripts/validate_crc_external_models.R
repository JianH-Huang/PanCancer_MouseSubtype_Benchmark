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
map <- orthologues(map_file, "external_gene_name")
panel <- fread(file.path(atlas, "CRC_learned_gene_pairs.csv"))
reference <- fread(file.path(atlas, "CRC_human_holdout_performance.csv"))
classes <- paste0("CMS", 1:4)
genes <- unique(c(panel$gene_a, panel$gene_b))

original_metadata <- read_series_fields(file.path(inputs, "GSE112774_series_matrix.txt.gz"),
                     c("geo_accession", "title", "characteristics_ch1"), c(characteristics_ch1 = "genotype: "))
original <- fread(file.path(atlas, "CRC_mouse_sample_scores.csv"))[cohort == "GSE112774"]
original[, genotype := original_metadata$characteristics_ch1[match(sample, original_metadata$geo_accession)]]
stopifnot(nrow(original) == 16L, all(table(original$model) == 4L), !anyNA(original$genotype),
          startsWith(original[model == "BT", genotype][1L], "genotype: BrafV600E;Tgfbr2-/-"),
          grepl("Rnf43", original[model == "BTPRZ", genotype][1L]))

orthogonal <- data.table(model = c("BT", "BTPRZ"),
                         desmoplastic_stromal_reaction_percent = c(33, 85),
                         pathology_source = "Lannagan et al., Results, Figure 4 and Supplementary Table 3",
                         doi = "10.1136/gutjnl-2017-315920")
original_summary <- original[, .(n_rna = .N, CMS4_median = median(CMS4),
                                 CMS4_first = sum(candidate == "CMS4")), by = model]
pathology_comparison <- merge(original_summary, orthogonal, by = "model")

series <- file.path(inputs, "GSE307773_series_matrix.txt.gz")
meta <- read_series_fields(series, c("geo_accession", "title", "source_name_ch1", "description"),
                           c(description = "Library name: "))
characteristic <- function(key) {
  prefix <- paste0(key, ": ")
  z <- read_series_fields(series, "characteristics_ch1", c(characteristics_ch1 = prefix))[[1L]]
  substring(z, nchar(prefix) + 1L)
}
meta[, `:=`(type = characteristic("sample type"), treatment = characteristic("treatment"),
            genotype = characteristic("genotype"), induction = characteristic("induction method"))]
meta <- meta[source_name_ch1 == "Colon" & type == "Tumour" & treatment == "N/A"]
meta <- meta[, .(sample = geo_accession, title, column = sub("^Library name: ", "", description),
                  model = sub(" .*", "", title), genotype, induction, cohort = "GSE307773")]
stopifnot(nrow(meta) == 48L, !anyDuplicated(meta$sample), !anyDuplicated(meta$column),
          setequal(meta$model, c("AK", "Apc", "BA", "BPA", "BPNA")),
          !any(meta$sample %chin% fread(file.path(atlas, "CRC_mouse_sample_scores.csv"))$sample))

path <- file.path(inputs, "GSE307773_MAPK_paper_GS_counts_batch_corrected_raw_counts.csv.gz")
gene_column <- names(fread(path, nrows = 0L))[1L]
counts <- fread(path, select = c(gene_column, meta$column))
mouse_symbols <- map$mouse[match(genes, map$symbol)]
counts <- counts[get(gene_column) %chin% mouse_symbols]
stopifnot(!anyDuplicated(counts[[1L]]), identical(names(counts)[-1L], meta$column))
x <- as.matrix(counts[, -1L])
colnames(x) <- meta$sample
expression <- symbol_matrix(x, counts[[1L]], map, "mouse")
measured <- panel[gene_a %chin% rownames(expression) & gene_b %chin% rownames(expression)]
coverage <- measured[, .(pairs = .N), by = .(class_a, class_b)]
stopifnot(nrow(panel) == 120L, nrow(measured) == 119L,
          sum(coverage[class_b == "CMS4", pairs]) == 60L, all(is.finite(x)), all(x >= 0))
scores <- votes(expression, measured, classes)
external <- data.table(meta, as.data.table(scores), candidate = unname(predict_votes(scores)))
external[, cms4_margin := CMS4 - pmax(CMS1, CMS2, CMS3)]
external[, cms4_patient_q25 := reference[subtype == "CMS4", human_q25]]
summary <- external[, .(n = .N, med_CMS1 = median(CMS1), med_CMS2 = median(CMS2), med_CMS3 = median(CMS3),
                         med_CMS4 = median(CMS4), CMS4_first = sum(candidate == "CMS4"),
                         CMS4_at_patient_q25 = sum(CMS4 >= cms4_patient_q25 - 1e-9)), by = model]
summary[, candidate := unname(predict_votes(as.matrix(.SD))), .SDcols = paste0("med_", classes)]
summary[, candidate := sub("^med_", "", candidate)]

out <- file.path(manuscript, "orthogonal_validation")
dir.create(out, showWarnings = FALSE)
fwrite(pathology_comparison, file.path(out, "crc_orthotopic_pathology_comparison.csv"))
fwrite(coverage, file.path(out, "crc_GSE307773_pair_coverage.csv"))
fwrite(external, file.path(out, "crc_GSE307773_untreated_colon_scores.csv"))
fwrite(summary, file.path(out, "crc_GSE307773_model_scores.csv"))
print(pathology_comparison)
print(summary)
