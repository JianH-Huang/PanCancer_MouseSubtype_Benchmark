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
source(file.path(manuscript, "rank_centroid_scores.R"))

map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
reference <- fread(file.path(atlas, "BRCA_human_holdout_performance.csv"))
panel <- fread(file.path(atlas, "BRCA_learned_gene_pairs.csv"))
classes <- sort(reference$subtype)

series_file <- file.path(inputs, "GSE206068_series_matrix.txt.gz")
meta <- read_series_fields(series_file, c("geo_accession", "title", "description", "source_name_ch1", "characteristics_ch1"),
                           c(characteristics_ch1 = "genotype: "))
setnames(meta, c("geo_accession", "description"), c("sample", "count_column"))
meta[, specimen := sub("^[0-9]+_", "", count_column)]
meta[, model := fcase(characteristics_ch1 == "genotype: Brca1fl/fl/Trp53fl/fl/TgK18GT121Tg/+", "B1/P/Rbf",
                      characteristics_ch1 == "genotype: Brca1fl/fl/Trp53fl/fl", "B1/P",
                      characteristics_ch1 == "genotype: Trp53fl/fl/TgK18GT121Tg/+", "P/Rbf",
                      characteristics_ch1 == "genotype: wild type", "Normal gland", default = NA_character_)]
stopifnot(!anyNA(meta$model), !anyDuplicated(meta$sample), !anyDuplicated(meta$specimen),
          identical(as.integer(table(meta$model)), c(5L, 5L, 3L, 5L)),
          all(startsWith(meta$title, meta$specimen)),
          identical(meta$model != "Normal gland", meta$source_name_ch1 == "mammary tumor"))
meta[, model_ihc := fcase(model %chin% c("B1/P/Rbf", "P/Rbf"), "HR-positive",
                         model == "B1/P", "HR-negative", default = "Normal gland")]
meta[, publication_model_centroid := fcase(model_ihc == "HR-positive", "LumB",
                                           model_ihc == "HR-negative", "Basal", default = NA_character_)]
old <- fread(file.path(atlas, "BRCA_mouse_sample_scores.csv"))
new <- fread(file.path(manuscript, "model_validation/breast_mouse_cohort_sample_scores.csv"))
stopifnot(!any(meta$sample %chin% c(old$sample, new$sample)))

path <- file.path(inputs, "GSE206068_RawCountFile_rsemgenes.txt.gz")
counts <- fread(cmd = paste("gzip -dc", shQuote(path)))
raw <- as.matrix(counts[, meta$count_column, with = FALSE])
stopifnot(identical(colnames(raw), meta$count_column), all(is.finite(raw)), all(raw >= 0))
colnames(raw) <- meta$sample
gene_ids <- sub("[._].*$", "", counts$gene_id)
is_mouse_gene <- grepl("^ENSMUSG[0-9]+$", gene_ids)
stopifnot(sum(is_mouse_gene) > 18000L, !anyDuplicated(gene_ids[is_mouse_gene]))
expression <- symbol_matrix(raw[is_mouse_gene, , drop = FALSE], gene_ids[is_mouse_gene],
                            orthologues(map_file, "ensembl_gene_id"), "mouse")
stopifnot(all(unique(c(panel$gene_a, panel$gene_b, "ESR1", "PGR")) %chin% rownames(expression)))
scores <- votes(expression, panel, classes)
rank_axis <- function(scores) {
  pmax(scores[, "LumA"], scores[, "LumB"]) - pmax(scores[, "Basal"], scores[, "Her2"])
}

masked <- panel[!(gene_a %chin% c("ESR1", "PGR", "ERBB2") | gene_b %chin% c("ESR1", "PGR", "ERBB2"))]
stopifnot(nrow(panel) == 120L, nrow(masked) == 115L, nrow(unique(masked[, .(class_a, class_b)])) == 6L)
masked_scores <- votes(expression, masked, classes)
human <- fread(file.path(atlas, "BRCA_human_holdout_scores.csv"))
human_margin <- rank_axis(as.matrix(human[, ..classes]))
human_luminal <- human$reference %chin% c("LumA", "LumB")
stopifnot(length(human_luminal) == 315L)
human_summary <- data.table(n_luminal = sum(human_luminal), n_nonluminal = sum(!human_luminal),
                            luminal_margin_above_zero = sum(human_luminal & human_margin > 1e-9),
                            nonluminal_margin_below_zero = sum(!human_luminal & human_margin < -1e-9),
                            auc = class_auc(human_margin, human_luminal))
marker_cpm <- sweep(expression[c("ESR1", "PGR"), , drop = FALSE], 2L, colSums(raw) / 1e6, "/")
marker_log <- log2(marker_cpm + .5)
x <- data.table(meta, as.data.table(scores), candidate = unname(predict_votes(scores)),
                luminal_margin = unname(rank_axis(scores)), margin_without_receptors = unname(rank_axis(masked_scores)),
                esr1_logcpm = marker_log["ESR1", ], pgr_logcpm = marker_log["PGR", ],
                receptor_logcpm_mean = colMeans(marker_log))
x[, top_score := pmax(Basal, Her2, LumA, LumB)]
x[, human_q25 := reference$human_q25[match(candidate, reference$subtype)]]
x[, reaches_q25 := candidate != "Tie" & top_score >= human_q25 - 1e-9]
x[, donor_link := fcase(specimen == "290860", "Source of orthotopic allograft in Szabova et al. Figure 3D",
                        default = NA_character_)]
tumors <- x[model != "Normal gland"]
methods <- c(luminal_margin = "Frozen gene-order luminal margin",
             margin_without_receptors = "Luminal margin omitting receptor pairs",
             esr1_logcpm = "Esr1 expression",
             pgr_logcpm = "Pgr expression",
             receptor_logcpm_mean = "Mean log expression of Esr1 and Pgr")
agreement <- rbindlist(lapply(names(methods), function(metric) {
  rbindlist(lapply(list(`Both HR-positive models` = tumors,
                        `B1/P/Rbf vs B1/P` = tumors[model != "P/Rbf"],
                        `P/Rbf vs B1/P` = tumors[model != "B1/P/Rbf"]), function(section) {
    hr_positive <- section$model_ihc == "HR-positive"
    data.table(n_hr_positive = sum(hr_positive), n_hr_negative = sum(!hr_positive),
               auc = class_auc(section[[metric]], hr_positive))
  }), idcol = "comparison")[, `:=`(measure = metric, description = methods[[metric]])]
}))
model_scores <- x[, c(list(n = .N, reaches_q25 = sum(reaches_q25), luminal_first = sum(candidate %chin% c("LumA", "LumB"))),
                    lapply(.SD, median)), by = .(model, model_ihc),
                  .SDcols = c(classes, "luminal_margin", "margin_without_receptors", "esr1_logcpm", "pgr_logcpm")]
model_scores[, candidate := unname(predict_votes(as.matrix(.SD))), .SDcols = classes]

out <- file.path(manuscript, "model_validation")
fwrite(x, file.path(out, "brca_GSE206068_phenotype_sample_scores.csv"))
fwrite(model_scores, file.path(out, "brca_GSE206068_phenotype_model_scores.csv"))
fwrite(agreement, file.path(out, "brca_GSE206068_hr_status_comparison.csv"))
fwrite(human_summary, file.path(out, "brca_luminal_margin_human_holdout.csv"))

brca_training <- load_brca(project, map_file, inputs)
centroid <- fit_centroids(brca_training$train, classes)
gene_sets <- list(`All-orthologue centroid` = intersect(rownames(centroid), rownames(expression)),
                  `Panel-gene centroid` = sort(unique(c(panel$gene_a, panel$gene_b))))
stopifnot(length(gene_sets[[1L]]) > 10000L, all(gene_sets[[2L]] %chin% rownames(centroid)))
previous <- fread(file.path(manuscript, "benchmark", "mouse_scores.csv"))[
  cancer == "BRCA" & method %chin% names(gene_sets)]
centroid_scores <- rbindlist(lapply(names(gene_sets), function(selected_method) {
  baseline_genes <- if (selected_method == "All-orthologue centroid") rownames(centroid) else gene_sets[[selected_method]]
  original <- score_centroids(brca_training$mouse, centroid, baseline_genes)
  known <- previous[method == selected_method]
  expect <- original[cbind(match(known$sample, rownames(original)), match(known$subtype, colnames(original)))]
  stopifnot(nrow(known) == 82L * 4L, max(abs(known$value - expect)) < 1e-10)

  sample_scores <- score_centroids(expression, centroid, gene_sets[[selected_method]])
  data.table(meta[, .(sample, specimen, model, model_ihc)], as.data.table(sample_scores),
             method = selected_method, genes = length(gene_sets[[selected_method]]),
             candidate = unname(predict_votes(sample_scores)), luminal_margin = unname(rank_axis(sample_scores)))
}))
fwrite(centroid_scores, file.path(out, "brca_GSE206068_phenotype_centroid_scores.csv"))
centroid_summary <- centroid_scores[, .(n = .N, n_luminal = sum(candidate %chin% c("LumA", "LumB")),
                                       candidates = paste(sort(unique(candidate)), collapse = ", ")),
                                   by = .(method, model, model_ihc, genes)]
fwrite(centroid_summary, file.path(out, "brca_GSE206068_phenotype_centroid_summary.csv"))
print(model_scores)
print(x[specimen == "290860", .(sample, specimen, model, Basal, Her2, LumA, LumB, candidate, donor_link)])
print(agreement[comparison == "Both HR-positive models"])
print(human_summary)
print(centroid_summary)
