#!/usr/bin/env Rscript
## Both sides of the match, measured with the same yardstick and without the gene-pair panel.
## Human iCluster 1 turned out to be the CTNNB1-poor, Wnt-low class, yet the mouse group that
## scores highest on iC1 is Ctnnb1 + Pten. This script measures the hepatic beta-catenin target
## programme in the mouse tumours themselves, so the discordance can be checked from the mouse
## side as well: if Ctnnb1 + Pten mice are Wnt-high while matching a Wnt-low human class, the
## transcriptome match and the driver route disagree, and that has to be said in the paper.
suppressPackageStartupMessages({library(data.table)})
setDTthreads(1L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(script))
manuscript <- dirname(here)
atlas <- dirname(manuscript)
out <- file.path(here, "genotype_validation")
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader); source(file.path(atlas, "gene_order_scores.R"))
workspace <- normalizePath(file.path(atlas, "../.."))
project <- normalizePath(file.path(workspace, "../../.."))
map <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
data <- load_hcc(project, map)
TARGETS <- c("GLUL", "LGR5", "AXIN2", "NOTUM", "TBX3", "RHBG", "SLC1A2", "ODAM", "CYP2E1")
present <- intersect(TARGETS, rownames(data$mouse))
cat(sprintf("beta-catenin target genes measured in the mouse matrix: %d of %d (%s)\n",
            length(present), length(TARGETS), paste(present, collapse = ", ")))
stopifnot(length(present) >= 5L)

## within-sample rank of each target among all genes, so no normalisation across studies is needed:
## this is the same rank-based footing the gene-order panel uses, and it is study-offset free.
ranks <- apply(data$mouse, 2L, function(x) rank(x, ties.method = "average") / length(x))
wnt <- data.table(sample = colnames(data$mouse), wnt_rank = colMeans(ranks[present, , drop = FALSE]))
meta <- data$mouse_meta[, .(sample, cohort, model, model_type)]
scores <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
d <- merge(merge(meta, wnt, by = "sample"), scores[, .(sample, iC1, iC2, iC3, candidate)], by = "sample")
g <- d[cohort == "GSE273806" & model_type == "GEMM"]
for (gene in c("Ctnnb1", "Pten", "MYC")) g[, (gene) := grepl(gene, model, fixed = TRUE)]
stopifnot(nrow(g) == 153L)

## ---- does the Wnt programme behave as the genotypes say it should? ---------------------------
cat("\n--- beta-catenin target rank by genotype cell, GSE273806 GEMM ---\n")
cell <- g[, .(genotypes = uniqueN(model), profiles = .N, wnt_rank = median(wnt_rank),
              iC1 = median(iC1), iC3 = median(iC3)), by = .(Ctnnb1, Pten, MYC)]
setorder(cell, -Ctnnb1, -Pten, -MYC)
print(cell)
sane <- wilcox.test(g[Ctnnb1 == TRUE, wnt_rank], g[Ctnnb1 == FALSE, wnt_rank])
cat(sprintf("\nsanity check: Ctnnb1-driven tumours %.3f vs Ctnnb1-free %.3f, Wilcoxon p = %.3g\n",
            g[Ctnnb1 == TRUE, median(wnt_rank)], g[Ctnnb1 == FALSE, median(wnt_rank)], sane$p.value))
## the target cell against the rest: is it Wnt-high while scoring iC1-high?
g[, target_cell := Ctnnb1 & Pten & !MYC]
tc <- g[, .(profiles = .N, wnt_rank = median(wnt_rank), iC1 = median(iC1), iC3 = median(iC3)), by = target_cell]
setorder(tc, -target_cell)
wt <- wilcox.test(g[target_cell == TRUE, wnt_rank], g[target_cell == FALSE, wnt_rank])
cat(sprintf("\nCtnnb1+Pten without MYC: Wnt rank %.3f, iC1 %.1f | all other GEMM tumours: Wnt rank %.3f, iC1 %.1f (Wilcoxon p = %.3g)\n",
            tc$wnt_rank[1], tc$iC1[1], tc$wnt_rank[2], tc$iC1[2], wt$p.value))
## and across the whole atlas: does a higher Wnt programme go with iC1 or with iC3?
grp <- d[model_type %chin% c("GEMM", "GEMM_TOX"), .(profiles = .N, wnt_rank = median(wnt_rank),
          iC1 = median(iC1), iC3 = median(iC3)), by = .(cohort, model)][profiles >= 3L]
c1 <- suppressWarnings(cor.test(grp$wnt_rank, grp$iC1, method = "spearman"))
c3 <- suppressWarnings(cor.test(grp$wnt_rank, grp$iC3, method = "spearman"))
cat(sprintf("\nAcross %d genetic mouse groups in the atlas: Wnt rank vs iC1 score rho = %+.2f (p = %.3g); vs iC3 rho = %+.2f (p = %.3g)\n",
            nrow(grp), c1$estimate, c1$p.value, c3$estimate, c3$p.value))
fwrite(cell, file.path(out, "mouse_wnt_by_design_cell.csv"))
fwrite(g[, .(sample, cohort, model, Ctnnb1, Pten, MYC, target_cell, wnt_rank, iC1, iC2, iC3, candidate)],
       file.path(out, "mouse_wnt_sample_scores.csv"))
fwrite(grp[order(-wnt_rank)], file.path(out, "mouse_wnt_by_group.csv"))
fwrite(data.table(comparison = c("Ctnnb1-driven vs Ctnnb1-free, GSE273806 GEMM",
                                 "Ctnnb1+Pten without MYC vs other GSE273806 GEMM",
                                 "Wnt rank vs iC1 across atlas genetic groups",
                                 "Wnt rank vs iC3 across atlas genetic groups"),
                  statistic = c("Wilcoxon", "Wilcoxon", "Spearman rho", "Spearman rho"),
                  value = c(NA, NA, c1$estimate, c3$estimate),
                  p = c(sane$p.value, wt$p.value, c1$p.value, c3$p.value)),
       file.path(out, "mouse_wnt_tests.csv"))
cat("\nDONE\n")
