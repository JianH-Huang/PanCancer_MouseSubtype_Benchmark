#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
manuscript <- dirname(normalizePath(script))
atlas <- dirname(manuscript)
project <- normalizePath(file.path(atlas, "../../../../.."))
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))
map <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
heldout <- load_hcc(project, map)
panel <- fread(file.path(atlas, "HCC_learned_gene_pairs.csv"))
classes <- sort(unique(heldout$heldout_labels$class))
human <- fread(file.path(atlas, "HCC_human_holdout_scores.csv"))
scored <- votes(heldout$holdout, panel, classes)
stopifnot(identical(colnames(heldout$holdout), human$sample),
          identical(heldout$heldout_labels$class, human$reference),
          identical(human$candidate, unname(predict_votes(scored))),
          isTRUE(all.equal(unname(scored), unname(as.matrix(human[, ..classes])), tolerance = 1e-12)))

set.seed(1126L)
per_contrast <- rbindlist(lapply(split(panel, by = c("class_a", "class_b")), function(pairs) {
  labels <- unlist(pairs[1L, .(class_a, class_b)], use.names = FALSE)
  use <- human$reference %chin% labels
  reference <- human$reference[use]
  a <- reference == labels[1L]
  score <- votes(heldout$holdout[, use, drop = FALSE], pairs, labels)
  margin <- scored[use, labels[1L]] - scored[use, labels[2L]]
  pair_score <- score[, 1L]
  bootstrap <- replicate(4000L, {
    x <- c(sample(pair_score[a], replace = TRUE), sample(pair_score[!a], replace = TRUE))
    class_auc(x, c(rep(TRUE, sum(a)), rep(FALSE, sum(!a))))
  })
  interval <- unname(quantile(bootstrap, c(.025, .975)))
  data.table(class_a = labels[1L], class_b = labels[2L], patients_a = sum(a), patients_b = sum(!a),
             a_correct_at_50 = sum(score[a, 1L] > 50), b_correct_at_50 = sum(score[!a, 1L] < 50),
             tied_at_50 = sum(predict_votes(score) == "Tie"),
             median_a_score_a = median(score[a, 1L]), median_a_score_b = median(score[!a, 1L]),
             auc_with_pair_votes = class_auc(pair_score, a),
             auc_with_multiclass_margin = class_auc(margin, a),
             auc_pair_lower = interval[1L], auc_pair_upper = interval[2L])
}))
confusion <- as.data.table(table(reference = human$reference, candidate = human$candidate))
fwrite(per_contrast, file.path(manuscript, "HCC_holdout_pairwise_diagnostics.csv"))
fwrite(confusion, file.path(manuscript, "HCC_holdout_confusion.csv"))
recall <- human[, {
  correct <- sum(reference == candidate)
  interval <- binom.test(correct, .N)$conf.int
  .(n = .N, correct, recall = correct / .N, lower = interval[1L], upper = interval[2L])
}, by = reference]
dir.create(file.path(manuscript, "reviewer_checks"), showWarnings = FALSE)
fwrite(recall, file.path(manuscript, "reviewer_checks/hcc_holdout_recall_intervals.csv"))
print(per_contrast)
print(recall)
