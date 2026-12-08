#!/usr/bin/env Rscript
# End-to-End Acceptance Test for PanCancer_MouseSubtype_Benchmark
# Verifies that:
#   1. All 10 bundled locked panels (6 core cancers + 4 extra HCC taxonomies) load cleanly.
#   2. Scoring the bundled real GSE84447 LUAD expression matrix with locked_panels/LUAD_learned_gene_pairs.csv
#      via R/gene_order_benchmark.R reproduces the exact manuscript/CSV/HTML values:
#        - Kras;Trp53 (TnonMet) median TRU = 66.25 (n = 10)
#        - Normal_Lung median TRU = 58.75 (n = 2; individual profiles 55.00 and 62.50)
#        - Within-study tumour - normal score difference = +7.50
#   3. fit_gene_order_panel() uses the exact half-vote tie rule and returns the standard panel schema.
#   4. Missing values and missing genes are counted for each sample and never hidden by the remaining pairs.

suppressPackageStartupMessages(library(data.table))

# Resolve repository root whether called from repo root or tests/
repo_root <- if (file.exists("R/gene_order_benchmark.R")) "." else ".."
source(file.path(repo_root, "R/gene_order_benchmark.R"))

cat("=== 1. Validating all 10 bundled locked panels ===\n")
panel_files <- sort(list.files(file.path(repo_root, "locked_panels"), pattern = "\\.csv$", full.names = TRUE))
stopifnot(length(panel_files) == 10L)
for (pf in panel_files) {
  p <- normalize_panel_schema(fread(pf))
  stopifnot(nrow(p) >= 20L, all(c("class_a", "class_b", "gene_a", "gene_b") %chin% names(p)))
  cat(sprintf("  OK: %-42s (%3d pairs, %d classes)\n", basename(pf), nrow(p), length(unique(c(p$class_a, p$class_b)))))
}

cat("\n=== 2. End-to-End Scoring Case Study: GSE84447 LUAD (TRU within-study reference) ===\n")
luad_panel <- fread(file.path(repo_root, "locked_panels/LUAD_learned_gene_pairs.csv"))
expr_dt    <- fread(file.path(repo_root, "examples/example_luad_gse84447_expr.csv"))
meta_dt    <- fread(file.path(repo_root, "examples/example_luad_gse84447_meta.csv"))

expr_mat <- as.matrix(expr_dt[, -1, with = FALSE])
rownames(expr_mat) <- expr_dt$gene

scores <- score_gene_order_panel(expr_mat, luad_panel)
res <- merge(meta_dt, scores, by = "sample", sort = FALSE)
grp <- res[, .(n = .N, TRU_median = median(TRU), Prox_Prolif_median = median(Prox_Prolif),
               Prox_Inflam_median = median(Prox_Inflam)), by = .(cohort, model, site)]
print(grp)

t_tru <- grp[model == "Kras;Trp53 (TnonMet)"]$TRU_median
n_tru <- grp[model == "Normal_Lung"]$TRU_median
diff_tru <- t_tru - n_tru
norm_indiv <- sort(res[model == "Normal_Lung"]$TRU)

cat(sprintf("\nVerified GSE84447 TRU: Tumour median = %.2f | Normal median = %.2f (profiles: %.2f, %.2f) | Tumour - Normal = %+.2f\n",
            t_tru, n_tru, norm_indiv[1], norm_indiv[2], diff_tru))
stopifnot(abs(t_tru - 66.25) < 1e-6)
stopifnot(abs(n_tru - 58.75) < 1e-6)
stopifnot(abs(diff_tru - 7.50) < 1e-6)
stopifnot(all(abs(norm_indiv - c(55.0, 62.5)) < 1e-6))

cat("\n=== 3. Verifying tie-consistent half-vote rule in fit_gene_order_panel() ===\n")
set.seed(1)
toy_genes <- paste0("G", 1:20)
toy_mat <- matrix(0, nrow = 20, ncol = 12, dimnames = list(toy_genes, paste0("S", 1:12)))
# Make G1..G5 strictly higher in A, G6..G10 strictly higher in B, G11..G20 tied at 0
toy_mat[1:5, 1:6]   <- 10; toy_mat[1:5, 7:12]  <- 1
toy_mat[6:10, 1:6]  <- 1;  toy_mat[6:10, 7:12] <- 10
toy_lbl <- c(rep("A", 6), rep("B", 6))
toy_panel <- fit_gene_order_panel(toy_mat, toy_lbl, n_pairs = 5L)
stopifnot(nrow(toy_panel) == 5L, all(c("class_a", "class_b", "gene_a", "gene_b", "delta") %chin% names(toy_panel)))
toy_sc <- score_gene_order_panel(toy_mat, toy_panel)
stopifnot(all(toy_sc[1:6]$A == 100), all(toy_sc[7:12]$B == 100))

cat("\n=== 4. Panel coverage with missing values or genes ===\n")
stopifnot(all(scores$coverage_status == "complete"), all(scores$pairs_evaluated == 60L), all(scores$pairs_in_panel == 60L))
quiet <- function(...) suppressWarnings(score_gene_order_panel(...))

# Two subtypes (PAAD): one sample has all 20 pairs, one has a single pair, one has 10 and one has none
paad <- normalize_panel_schema(fread(file.path(repo_root, "locked_panels/PAAD_learned_gene_pairs.csv")))
pg <- unique(c(paad$gene_a, paad$gene_b))
stopifnot(nrow(paad) == 20L, length(pg) == 40L)        # each gene is used once
pm <- matrix(1, length(pg), 4, dimnames = list(pg, c("full", "one_pair", "ten_pairs", "none")))
pm[paad$gene_a, ] <- 10
pm[, "one_pair"] <- NA; pm[paad$gene_a[1], "one_pair"] <- 10; pm[paad$gene_b[1], "one_pair"] <- 1
pm[paad$gene_a[11:20], "ten_pairs"] <- NA; pm[, "none"] <- NA
warned <- FALSE
ps <- withCallingHandlers(score_gene_order_panel(pm, paad), warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
stopifnot(warned, identical(ps$pairs_evaluated, c(20L, 1L, 10L, 0L)), all(ps$pairs_in_panel == 20L),
          identical(ps$coverage_status, c("complete", "partial", "partial", "missing_contrast")),
          all(ps[1:3][[paad$class_a[1]]] == 100), is.na(ps[4][[paad$class_a[1]]]), is.na(ps$preferred[4]), is.na(ps$top_score[4]))
strict <- quiet(pm, paad, min_pairs = 10L)
stopifnot(identical(strict$coverage_status, c("complete", "missing_contrast", "partial", "missing_contrast")),
          is.na(strict$preferred[2]), strict$preferred[3] == paad$class_a[1])

# Three subtypes (LUAD): one sample has no usable pairs in one contrast
luad <- normalize_panel_schema(luad_panel)
con <- unique(luad[, .(class_a, class_b)])[1L]
gone <- luad[class_a == con$class_a & class_b == con$class_b]
other <- setdiff(unique(c(luad$class_a, luad$class_b)), unlist(con))
real <- expr_mat[, 1:2]; real[gone$gene_a, 2L] <- NA
ls3 <- quiet(real, luad)
left_luad <- luad[!(class_a == con$class_a & class_b == con$class_b), sum(!gene_a %chin% gone$gene_a & !gene_b %chin% gone$gene_a)]
stopifnot(identical(ls3$coverage_status, c("complete", "missing_contrast")), ls3$pairs_evaluated[2] == left_luad,
          ls3$min_pairs_per_contrast[2] == 0L, is.na(ls3$preferred[2]), is.na(ls3$top_score[2]),
          is.na(ls3[2][[con$class_a]]), is.na(ls3[2][[con$class_b]]))
if (!any(gone$gene_a %chin% luad[class_a == other | class_b == other, c(gene_a, gene_b)]))
  stopifnot(abs(ls3[2][[other]] - score_gene_order_panel(expr_mat[, 1:2], luad)[2][[other]]) < 1e-9)

# The same contrast is absent for every sample: the scores must not come from the other contrasts
absent <- quiet(expr_mat[setdiff(rownames(expr_mat), gone$gene_a), 1:2], luad)
stopifnot(all(absent$coverage_status == "missing_contrast"), all(is.na(absent$preferred)),
          all(is.na(absent[[con$class_a]])), all(is.na(absent[[con$class_b]])))
cat("  OK: coverage is counted per sample, and missing contrasts give NA instead of a partial score\n")

cat("\nALL END-TO-END R ACCEPTANCE TESTS PASSED!\n")
