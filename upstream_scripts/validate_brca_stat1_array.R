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
panel <- fread(file.path(atlas, "BRCA_learned_gene_pairs.csv"))
classes <- sort(union(panel$class_a, panel$class_b))
map <- orthologues(map_file, "external_gene_name")

series <- file.path(inputs, "GSE31942_series_matrix.txt.gz")
meta <- read_series_fields(series, c("geo_accession", "title", "source_name_ch1"))
stopifnot(nrow(meta) == 5L, !anyDuplicated(meta$geo_accession),
          all(meta$source_name_ch1 == "primary STAT1-/- mammary tumor"))
setnames(meta, "geo_accession", "sample")
values <- fread(cmd = paste("gzip -dc", shQuote(series)), skip = '"ID_REF"',
                select = c("ID_REF", meta$sample), fill = TRUE)
values <- values[ID_REF != "!series_matrix_table_end"]
stopifnot(nrow(values) > 40000L, !anyDuplicated(values$ID_REF))

platform <- file.path(inputs, "GPL1261.annot.gz")
probes <- fread(cmd = paste("gzip -dc", shQuote(platform), "| cut -f1,3"), skip = "ID\tGene symbol",
                sep = "\t", quote = "", header = TRUE, fill = TRUE)
probes <- probes[grepl("^[[:alnum:]_.-]+$", `Gene symbol`)]
probes[, human_symbol := map$symbol[match(`Gene symbol`, map$mouse)]]
probes <- probes[!is.na(human_symbol), .(ID_REF = ID, human_symbol)]
stopifnot(!anyDuplicated(probes$ID_REF))
measured <- merge(probes, values, by = "ID_REF", sort = FALSE)
measured[, (meta$sample) := lapply(.SD, as.numeric), .SDcols = meta$sample]
stopifnot(nrow(measured) > 10000L, all(is.finite(as.matrix(measured[, meta$sample, with = FALSE]))))

as_expression <- function(reducer) {
  x <- measured[, lapply(.SD, reducer), by = human_symbol, .SDcols = meta$sample]
  result <- as.matrix(x[, -1L])
  rownames(result) <- x$human_symbol
  result
}
expression <- as_expression(median)
retained <- panel[gene_a %chin% rownames(expression) & gene_b %chin% rownames(expression)]
coverage <- merge(panel[, .(n_full = .N), by = .(class_a, class_b)],
                  retained[, .(n_measured = .N), by = .(class_a, class_b)],
                  by = c("class_a", "class_b"), all.x = TRUE)
stopifnot(nrow(coverage) == 6L, !anyNA(coverage$n_measured), min(coverage$n_measured) >= 15L)

to_scores <- function(expression, method) {
  x <- votes(expression, retained, classes)
  data.table(meta, as.data.table(x), method = method, candidate = unname(predict_votes(x)),
             luminal_margin = pmax(x[, "LumA"], x[, "LumB"]) - pmax(x[, "Basal"], x[, "Her2"]))
}
scores <- rbindlist(list(to_scores(expression, "Median probes"), to_scores(as_expression(mean), "Mean probes")))
out <- file.path(manuscript, "model_validation")
fwrite(scores, file.path(out, "brca_GSE31942_STAT1_sample_scores.csv"))
fwrite(coverage, file.path(out, "brca_GSE31942_STAT1_pair_coverage.csv"))
print(coverage)
print(scores[, .(sample, method, Basal, Her2, LumA, LumB, candidate, luminal_margin)])
