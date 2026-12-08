#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
workspace <- normalizePath(file.path(out, "../.."))
project <- normalizePath(file.path(workspace, "../../.."))
pilot <- file.path(workspace, "outputs/pancancer_mouse_subtype_pilot_2026-11-24")
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(out, "gene_order_scores.R"))
source(file.path(out, "fit_gene_order.R"))
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
target <- commandArgs(trailingOnly = TRUE)
stopifnot(length(target) == 1L, target %in% c("HCC", "CRC", "BRCA", "PAAD"))
save <- function(table, name) fwrite(table, file.path(out, paste0(target, "_", name, ".csv")))

data <- switch(target, HCC = load_hcc(project, map_file), CRC = load_crc(project, pilot, map_file),
               BRCA = load_brca(project, map_file, file.path(out, "inputs")),
               PAAD = load_paad(project, map_file, file.path(out, "inputs")))
class_names <- sort(unique(data$heldout_labels$class))
training <- lapply(data$train, function(x) list(ranks = rank_expression(x$expression), meta = x$meta))
stopifnot(all(vapply(training, function(x) setequal(x$meta$class, class_names), logical(1))))
panel <- rbindlist(lapply(combn(class_names, 2L, simplify = FALSE), function(c) find_pairs(training, c)))

validation <- votes(rank_expression(data$holdout), panel, class_names)
human <- cbind(data$heldout_labels[, .(sample, reference = class)], as.data.table(validation))
human[, candidate := predict_votes(validation)]
diagnostics <- rbindlist(lapply(class_names, function(label) {
  cases <- human$reference == label
  data.table(subtype = label, patients = sum(cases), correct = sum(human$candidate[cases] == label),
             auc = class_auc(human[[label]], cases), human_median = median(human[[label]][cases]),
             human_q25 = quantile(human[[label]][cases], .25), human_q75 = quantile(human[[label]][cases], .75))
}))

inputs <- rbindlist(list(
  rbindlist(lapply(names(training), function(name) training[[name]]$meta[, .N, by = class][, cohort := name])),
  human[, .N, by = .(class = reference)][, cohort := "Holdout"]
))
inputs[, orthologous_genes := nrow(data$holdout)]
save(panel, "learned_gene_pairs")
save(inputs, "human_input_counts")
save(human, "human_holdout_scores")
save(diagnostics, "human_holdout_performance")
print(inputs)
print(diagnostics)
stopifnot(all(c(panel$gene_a, panel$gene_b) %in% rownames(data$mouse)))

mouse_votes <- votes(rank_expression(data$mouse), panel, class_names)
samples <- cbind(data$mouse_meta, as.data.table(mouse_votes))
samples[, candidate := predict_votes(mouse_votes)]
long <- melt(samples, measure.vars = class_names, variable.name = "subtype", value.name = "score", variable.factor = FALSE)
atlas <- long[, .(samples = .N, score = median(score), q25 = quantile(score, .25), q75 = quantile(score, .75),
                  first = sum(candidate == subtype), tied = sum(candidate == "Tie")),
              by = .(cohort, model, site, model_type, subtype)]
atlas <- merge(atlas, diagnostics[, .(subtype, human_median)], by = "subtype")
atlas[, rank_for_subtype := frank(-round(score, 8L), ties.method = "min"), by = .(site, subtype)]
atlas[, rank_within_model := frank(-round(score, 8L), ties.method = "min"), by = .(cohort, model, site, model_type)]
atlas[, cancer := target]
setorder(atlas, site, subtype, rank_for_subtype, cohort, model)

save(samples, "mouse_sample_scores")
if (target == "PAAD") {
  uncertain <- "25-week pancreas, lesion status uncertain"
  save(atlas[site == uncertain], "KPCM_lesion_context")
  atlas <- atlas[site != uncertain]
}
save(atlas, "model_by_subtype")
print(atlas[rank_for_subtype == 1L & site != "Small Intestine",
            .(site, subtype, cohort, model, samples, score, first, human_median)])

if (target == "BRCA") {
  replication <- read_pymt_carcinomas(file.path(out, "inputs"), map_file)
  comparable <- panel[gene_a %chin% rownames(replication$expression) & gene_b %chin% rownames(replication$expression)]
  pairs_per_contrast <- comparable[, .N, by = .(class_a, class_b)]
  stopifnot(nrow(pairs_per_contrast) == choose(length(class_names), 2L), min(pairs_per_contrast$N) >= 15L)
  original <- data$mouse_meta[model == "MMTV-PYMT", .(sample, cohort, stage = "Untreated tumor")]
  genes <- unique(c(comparable$gene_a, comparable$gene_b))
  combined <- cbind(data$mouse[genes, original$sample, drop = FALSE], replication$expression[genes, , drop = FALSE])
  score <- votes(rank_expression(combined), comparable, class_names)
  details <- cbind(rbind(original, replication$meta), as.data.table(score))
  details[, candidate := predict_votes(score)]
  save(details, "PyMT_cross_study_sample_scores")
  save(pairs_per_contrast, "PyMT_cross_study_pair_coverage")
  summary <- melt(details, measure.vars = class_names, variable.name = "subtype", value.name = "score",
                  variable.factor = FALSE)[,
                 .(samples = .N, score = median(score), first = sum(candidate == subtype)),
                 by = .(cohort, stage, subtype)]
  save(summary, "PyMT_cross_study")
  print(summary)
}
