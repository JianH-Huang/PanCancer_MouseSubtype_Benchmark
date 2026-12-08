#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
manuscript <- dirname(normalizePath(script))
atlas <- dirname(manuscript)
inputs <- file.path(atlas, "inputs")
out <- file.path(manuscript, "tissue_compartment_validation")
dir.create(out, showWarnings = FALSE)
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))
panel <- fread(file.path(atlas, "CRC_learned_gene_pairs.csv"))
classes <- paste0("CMS", 1:4)
genes <- unique(c(panel$gene_a, panel$gene_b))

read_table <- function(path, begin, end) {
  lines <- readLines(gzfile(path))
  start <- which(startsWith(lines, begin))
  last <- which(startsWith(lines, end))
  stopifnot(length(start) == 1L, length(last) == 1L, last > start)
  fread(text = paste(lines[seq.int(start + 1L, last - 1L)], collapse = "\n"),
        na.strings = c("", "NA", "null"), showProgress = FALSE)
}

read_cohort <- function(cohort, matrix_name, platform, soft = FALSE) {
  path <- file.path(inputs, matrix_name)
  meta <- read_series_fields(path, c("geo_accession", "title", "source_name_ch1"))
  setnames(meta, "geo_accession", "sample")
  meta[, cohort := cohort]
  dat <- read_table(path, "!series_matrix_table_begin", "!series_matrix_table_end")
  stopifnot(identical(names(dat), c("ID_REF", meta$sample)), !anyDuplicated(dat$ID_REF))
  if (soft) {
    anno <- read_table(file.path(inputs, paste0(platform, "_table.soft.gz")),
                       "!platform_table_begin", "!platform_table_end")
    anno <- anno[, .(ID = as.character(ID), symbol = trimws(GENE_SYMBOL))]
  } else {
    path <- file.path(inputs, paste0(platform, ".annot.gz"))
    extraction <- paste("gzip -dc", shQuote(path), "| awk", shQuote('/^ID\t/{active=1} /^!platform_table_end/{exit} active{print}'))
    anno <- fread(cmd = extraction, select = c("ID", "Gene symbol"), na.strings = c("", "NA"))
    setnames(anno, "Gene symbol", "symbol")
    anno[, symbol := trimws(symbol)]
  }
  anno <- anno[!is.na(ID) & !is.na(symbol) & grepl("^[A-Za-z0-9.-]+$", symbol)]
  anno <- unique(anno)[, if (.N == 1L) .SD, by = ID][symbol %chin% genes]
  dat[, symbol := anno$symbol[match(as.character(ID_REF), anno$ID)]]
  dat <- dat[!is.na(symbol)]
  expression <- as.matrix(dat[, meta$sample, with = FALSE])
  complete <- rowSums(!is.finite(expression)) == 0L
  expression <- expression[complete, , drop = FALSE]
  symbol <- dat$symbol[complete]
  mean_expr <- rowsum(expression, symbol)
  mean_expr <- mean_expr / as.numeric(table(symbol)[rownames(mean_expr)])
  median_expr <- t(vapply(rownames(mean_expr), function(gene) {
    apply(expression[symbol == gene, , drop = FALSE], 2L, median)
  }, numeric(ncol(expression))))
  colnames(median_expr) <- meta$sample
  list(meta = meta, mean = mean_expr, median = median_expr)
}

micro <- read_cohort("GSE35602", "GSE35602-GPL6480_series_matrix.txt.gz", "GPL6480")
micro$meta[, `:=`(case = sub("[_,].*$", "", source_name_ch1),
                  compartment = fifelse(endsWith(title, "_gene_str"), "Stroma", "Epithelium"),
                  context = fifelse(startsWith(source_name_ch1, "CRC-"), "Tumor", "Normal"))]
stopifnot(nrow(micro$meta) == 34L, all(table(micro$meta$case, micro$meta$compartment) == 1L),
          sum(micro$meta$context == "Tumor") == 26L,
          all(endsWith(micro$meta[compartment == "Epithelium", title], "_gene_epi")))

sorted <- read_cohort("GSE39396", "GSE39396_series_matrix.txt.gz", "GPL13158")
fractions <- c(Epcam = "Epithelium", FAP = "Fibroblasts", CD31 = "Endothelium", CD45 = "Leukocytes")
sorted$meta[, `:=`(case = sub("^patient ", "", source_name_ch1),
                   compartment = unname(fractions[sub(" .*", "", title)]), context = "Tumor")]
stopifnot(nrow(sorted$meta) == 24L, sum(is.na(sorted$meta$compartment)) == 0L,
          all(table(sorted$meta$case, sorted$meta$compartment) == 1L))

adjacent <- read_cohort("GSE136735", "GSE136735_series_matrix.txt.gz", "GPL16699", soft = TRUE)
adjacent$meta[, `:=`(case = sub("^.*_patient([0-9]+) .*$", "\\1", title), compartment = "Stroma",
                     context = fifelse(startsWith(title, "TumorStroma"), "Tumor", "Adjacent normal"))]
stopifnot(nrow(adjacent$meta) == 12L, !anyDuplicated(adjacent$meta, by = c("case", "context")),
          length(intersect(adjacent$meta[context == "Tumor", case],
                           adjacent$meta[context == "Adjacent normal", case])) == 4L)

cohorts <- list(GSE35602 = micro, GSE39396 = sorted, GSE136735 = adjacent)
shared_genes <- intersect(rownames(micro$mean), rownames(sorted$mean))
measured <- function(expression, shared = FALSE) {
  available <- if (shared) shared_genes else rownames(expression)
  panel[gene_a %chin% available & gene_b %chin% available]
}

run <- function(cohort, aggregation, analysis) {
  x <- cohort[[aggregation]]
  pairs <- measured(x, shared = analysis == "Same pairs across tumor series")
  coverage <- pairs[, .(pairs = .N), by = .(class_a, class_b)]
  stopifnot(nrow(coverage) == 6L, min(coverage$pairs) >= 12L,
            identical(rownames(cohort$mean), rownames(cohort$median)))
  scores <- votes(x, pairs, classes)
  result <- data.table(cohort$meta, as.data.table(scores), candidate = unname(predict_votes(scores)),
                       aggregation, analysis)
  result[, cms4_margin := CMS4 - pmax(CMS1, CMS2, CMS3)]
  coverage[, `:=`(cohort = unique(result$cohort), aggregation = aggregation, analysis = analysis)]
  list(scores = result, coverage = coverage)
}

runs <- c(lapply(cohorts, run, aggregation = "mean", analysis = "Cohort-specific pairs"),
          lapply(cohorts, run, aggregation = "median", analysis = "Cohort-specific pairs"),
          lapply(cohorts[1:2], run, aggregation = "mean", analysis = "Same pairs across tumor series"))
scores <- rbindlist(lapply(runs, `[[`, "scores"))
coverage <- rbindlist(lapply(runs, `[[`, "coverage"))

compare <- function(x, test, reference, key, scope, by_field) {
  keep <- c("cohort", "case", "aggregation", "analysis")
  first <- x[get(by_field) == test, c(keep, "CMS4", "cms4_margin"), with = FALSE]
  second <- x[get(by_field) == reference, c(keep, "CMS4", "cms4_margin"), with = FALSE]
  setnames(first, c("CMS4", "cms4_margin"), c("test_score", "test_margin"))
  setnames(second, c("CMS4", "cms4_margin"), c("reference_score", "reference_margin"))
  z <- merge(first, second, by = keep)
  z[, `:=`(comparison = key, context = scope, difference = test_score - reference_score,
           margin_difference = test_margin - reference_margin)]
  z
}
pairs <- rbindlist(list(
  compare(scores[cohort == "GSE35602" & context == "Tumor"], "Stroma", "Epithelium", "Stroma vs epithelium", "Tumor", "compartment"),
  compare(scores[cohort == "GSE35602" & context == "Normal"], "Stroma", "Epithelium", "Stroma vs epithelium", "Normal", "compartment"),
  compare(scores[cohort == "GSE39396"], "Fibroblasts", "Epithelium", "Fibroblasts vs epithelium", "Tumor", "compartment"),
  compare(scores[cohort == "GSE39396"], "Endothelium", "Epithelium", "Endothelium vs epithelium", "Tumor", "compartment"),
  compare(scores[cohort == "GSE39396"], "Leukocytes", "Epithelium", "Leukocytes vs epithelium", "Tumor", "compartment"),
  compare(scores[cohort == "GSE136735"], "Tumor", "Adjacent normal", "Tumor vs adjacent stroma", "Matched tumor–normal", "context")
))

summaries <- pairs[, {
  positive <- sum(difference > 1e-9)
  negative <- sum(difference < -1e-9)
  .(pairs = .N, positive, negative, tied = .N - positive - negative,
    median_test = median(test_score), median_reference = median(reference_score),
    median_difference = median(difference), median_margin_difference = median(margin_difference),
    sign_p = if (positive + negative > 0L) binom.test(positive, positive + negative)$p.value else 1)
}, by = .(cohort, context, comparison, aggregation, analysis)]
summaries[, primary := context == "Tumor" & comparison %chin% c("Stroma vs epithelium", "Fibroblasts vs epithelium") &
                        aggregation == "mean" & analysis == "Cohort-specific pairs"]
summaries[, sign_p_holm := NA_real_]
summaries[primary == TRUE, sign_p_holm := p.adjust(sign_p, method = "holm")]

for (name in c("scores", "coverage", "pairs", "summaries")) {
  fwrite(get(name), file.path(out, paste0("crc_compartment_", name, ".csv")))
}
print(summaries[aggregation == "mean" & analysis == "Cohort-specific pairs"])

project <- normalizePath(file.path(atlas, "../../../../.."))
pilot <- file.path(dirname(atlas), "pancancer_mouse_subtype_pilot_2026-11-24")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
map <- orthologues(map_file, "external_gene_name")
archive <- file.path(pilot, "background_v2/inputs/GSE112774_RAW.tar")
mouse <- read_orthotopic_crc(archive, map, include_normal = TRUE)
mouse_panel <- measured(mouse$expression)
stopifnot(nrow(mouse_panel) == nrow(panel))
mouse_votes <- votes(mouse$expression, mouse_panel, classes)
mouse_meta <- read_series_fields(file.path(inputs, "GSE112774_series_matrix.txt.gz"),
                                 c("geo_accession", "title", "source_name_ch1"))
mouse_scores <- cbind(mouse$meta, as.data.table(mouse_votes))
mouse_scores[, `:=`(title = mouse_meta$title[match(sample, mouse_meta$geo_accession)],
                     source = mouse_meta$source_name_ch1[match(sample, mouse_meta$geo_accession)],
                     candidate = unname(predict_votes(mouse_votes)))]
core <- fread(file.path(atlas, "CRC_mouse_sample_scores.csv"))[cohort == "GSE112774"]
observed <- mouse_scores[match(core$sample, sample)]
stopifnot(identical(core$model, observed$model), all(core$candidate == observed$candidate),
          isTRUE(all.equal(as.matrix(observed[, ..classes]), as.matrix(core[, ..classes]))),
          nrow(mouse_scores[source == "Normal colon" & model == "Normal colon"]) == 4L)
mouse_summary <- mouse_scores[, .(profiles = .N, CMS4_median = median(CMS4),
                                 CMS4_first = sum(candidate == "CMS4")), by = model]
fwrite(mouse_scores, file.path(out, "crc_GSE112774_mouse_scores_with_normal.csv"))
fwrite(mouse_summary, file.path(out, "crc_GSE112774_mouse_groups_with_normal.csv"))
print(mouse_summary)
