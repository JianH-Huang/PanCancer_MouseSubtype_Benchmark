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

geo <- read_series_fields(file.path(inputs, "GSE298580-GPL24247_series_matrix.txt.gz"),
                          c("geo_accession", "title", "source_name_ch1", "characteristics_ch1"),
                          c(characteristics_ch1 = "genotype: "))
geo[, model := sub("^genotype: ", "", characteristics_ch1)]
geo[, mouse := sub(",.*$", "", title)]
stopifnot(nrow(geo) == 14L, !anyDuplicated(geo$geo_accession), !anyDuplicated(geo$title), uniqueN(geo$mouse) == 8L,
          setequal(geo$model, c("KPC", "G53D-KPC")), geo[source_name_ch1 == "primary tumor", .N] == 8L)

counts <- as.data.table(openxlsx::read.xlsx(file.path(inputs, "GSE298580_mouse_RNA_seq_count.xlsx")))
titles <- unlist(counts[1L, -1L], use.names = FALSE)
stopifnot(setequal(titles, geo$title), identical(counts$X1[1:2], c("sample name", "gene")))
counts <- counts[-(1:2)]
panel <- fread(file.path(atlas, "PAAD_learned_gene_pairs.csv"))
classes <- c("Basal-like", "Classical")
genes <- sort(union(panel$gene_a, panel$gene_b))
counts <- counts[X1 %chin% map[symbol %chin% genes, mouse]]
stopifnot(!anyDuplicated(counts$X1))
values <- as.matrix(counts[, lapply(.SD, as.numeric), .SDcols = names(counts)[-1L]])
colnames(values) <- geo$geo_accession[match(titles, geo$title)]
expression <- symbol_matrix(values, counts$X1, map, "mouse")
retained <- panel[gene_a %chin% rownames(expression) & gene_b %chin% rownames(expression)]
stopifnot(nrow(retained) >= 15L, all(is.finite(expression)), all(expression >= 0))
values <- votes(expression[, geo$geo_accession, drop = FALSE], retained, classes)
scored <- data.table(geo[, .(sample = geo_accession, title, model, mouse, site = source_name_ch1)],
                     as.data.table(values), pairs = nrow(retained), candidate = unname(predict_votes(values)))
out <- file.path(manuscript, "orthogonal_validation")
dir.create(out, showWarnings = FALSE)
summary <- scored[, .(n = .N, classical_first = sum(candidate == "Classical"),
                      basal_first = sum(candidate == "Basal-like"), ties = sum(candidate == "Tie"),
                      classical_median = median(Classical), basal_median = median(`Basal-like`)), by = .(model, site)]
pairs <- dcast(scored, model + mouse ~ site, value.var = "Classical")
pairs <- pairs[!is.na(`metastatic tumor`)]
pairs[, classical_change := `metastatic tumor` - `primary tumor`]
stopifnot(nrow(pairs) == 6L, all(table(pairs$model) == 3L))
fwrite(scored, file.path(out, "paad_GSE298580_sample_scores.csv"))
fwrite(summary, file.path(out, "paad_GSE298580_model_scores.csv"))
fwrite(pairs, file.path(out, "paad_GSE298580_paired_site_scores.csv"))
fwrite(retained, file.path(out, "paad_GSE298580_measured_pairs.csv"))
print(summary)
print(pairs)
