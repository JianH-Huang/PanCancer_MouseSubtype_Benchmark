#!/usr/bin/env Rscript
## Validation of the Ctnnb1 x Pten effect on the human iC1 score (claim made 2026-11-27).
## The claim under test: inside GSE273806 GEMM tumours, Ctnnb1 and Pten together raise iC1 by
## about 16 points, neither gene alone does anything, MYC lowers it, and only that configuration
## reaches the patient iC1 lower quartile. Everything below tries to break the claim.
##
## The design audit (section 1) decides what is testable at all. It turns out the four
## Ctnnb1-negative genotypes are each defined by a driver that occurs nowhere else, so the full
## 2 x 2 interaction is only weakly identified. The analysis therefore separates
##   (a) the conditional Pten effect among the 15 Ctnnb1-positive genotypes  - well identified,
##   (b) the 2 x 2 interaction itself                                         - weakly identified,
## and tests each with exact permutation over genotype labels, not over profiles.
suppressPackageStartupMessages({library(data.table); library(sandwich); library(lmtest)})
setDTthreads(1L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(script))
manuscript <- dirname(here)
atlas <- dirname(manuscript)
out <- file.path(here, "genotype_validation")
dir.create(out, showWarnings = FALSE)
GENES <- c("Ctnnb1", "MYC", "Pten", "Cdkn2a", "Cdkn1a", "p53", "Notch1", "Axin1", "KRASG12D")
INT <- "Ctnnb1TRUE:PtenTRUE"
PTEN <- "PtenTRUE"
Q1 <- 70   # patient iC1 lower quartile, from Table_S4_model_selection_evidence.csv
add_indicators <- function(d) {
  for (gene in GENES) d[, (gene) := grepl(gene, model, fixed = TRUE)]
  d[, p53R172H := grepl("p53R172H", model, fixed = TRUE)]
  d[]
}
## returns NA rather than failing when a term has been aliased away by collinearity
est <- function(fit, term, vcov. = NULL) {
  t <- try(if (is.null(vcov.)) coeftest(fit) else coeftest(fit, vcov. = vcov.), silent = TRUE)
  if (inherits(t, "try-error") || !term %in% rownames(t)) return(c(estimate = NA_real_, se = NA_real_, p = NA_real_))
  c(estimate = unname(t[term, 1]), se = unname(t[term, 2]), p = unname(t[term, 4]))
}
row_of <- function(..., e) do.call(data.table, c(list(...), as.list(e)))
## coefficient of the last column of a fixed design, refit fast: used inside the permutation loops
coef_of <- function(X, y, which) {
  f <- .lm.fit(X, y)
  if (f$rank < ncol(X)) return(NA_real_)
  f$coefficients[which]
}

## ---- the data under test --------------------------------------------------------------------
h <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
g <- add_indicators(h[cohort == "GSE273806" & model_type == "GEMM"])
stopifnot(nrow(g) == 153L, uniqueN(g$model) == 20L, g[, uniqueN(site)] == 1L)
geno <- g[, c(.(n = .N, iC1 = median(iC1), iC2 = median(iC2), iC3 = median(iC3),
                reach = mean(iC1 >= Q1), iC1_calls = sum(candidate == "iC1")),
              lapply(.SD, first)), by = model, .SDcols = c(GENES, "p53R172H")]
setorder(geno, -iC1)
fwrite(geno, file.path(out, "genotype_summary.csv"))
cat(sprintf("profiles %d, genotypes %d, one study and one protocol\n\n", nrow(g), nrow(geno)))

## ---- 1 design audit: what the 153 profiles can and cannot identify ---------------------------
cells <- geno[, .(genotypes = .N, profiles = sum(n), median_iC1 = median(iC1),
                  genotypes_listed = paste(sort(model), collapse = "; ")), by = .(Ctnnb1, Pten, MYC)]
setorder(cells, -Ctnnb1, -Pten, -MYC)
fwrite(cells, file.path(out, "design_cells.csv"))
cat("--- 1 design cells ---\n"); print(cells[, .(Ctnnb1, Pten, MYC, genotypes, profiles, median_iC1)])
cat("\nThe whole Ctnnb1-negative arm, which is the only counterfactual the interaction has:\n")
print(geno[Ctnnb1 == FALSE, .(model, Pten, MYC, n, iC1)])
## a driver that appears in only one cell cannot be separated from that cell
alias <- rbindlist(lapply(GENES, function(x) {
  cell <- geno[get(x) == TRUE, uniqueN(paste(Ctnnb1, Pten))]
  data.table(gene = x, genotypes_with_gene = geno[get(x) == TRUE, .N],
             design_cells_entered = cell,
             varies_among_Ctnnb1_negative = uniqueN(geno[Ctnnb1 == FALSE][[x]]) > 1L,
             varies_among_Ctnnb1_positive = uniqueN(geno[Ctnnb1 == TRUE][[x]]) > 1L)
}))
fwrite(alias, file.path(out, "design_alias_check.csv"))
cat("\n"); print(alias)
cat("\nMYC is present in every Ctnnb1-negative genotype, so its effect is identified only inside\n",
    "the Ctnnb1-positive arm; Axin1 and KrasG12D each occur in one genotype, both of them in the\n",
    "Ctnnb1-negative Pten-negative cell, so adjusting for either removes that cell entirely.\n", sep = "")

## ---- 2 primary: does Pten raise iC1 among the Ctnnb1-positive genotypes? ---------------------
## 15 genotypes (7 with Pten, 8 without), 141 profiles. Nothing here depends on the thin
## Ctnnb1-negative arm, and the Pten label can be enumerated exhaustively.
gp <- g[Ctnnb1 == TRUE]; gpn <- geno[Ctnnb1 == TRUE]
cat(sprintf("\n--- 2 Pten effect among Ctnnb1-positive tumours: %d profiles, %d genotypes (%d with Pten) ---\n",
            nrow(gp), nrow(gpn), gpn[Pten == TRUE, .N]))
f_prof <- lm(iC1 ~ Pten + MYC, gp)
f_geno <- lm(iC1 ~ Pten + MYC, gpn)
primary <- rbindlist(list(
  row_of(analysis = "Profile level, ordinary SE", unit = sprintf("%d profiles", nrow(gp)),
         e = est(f_prof, PTEN)),
  row_of(analysis = "Profile level, SE clustered by genotype", unit = sprintf("%d profiles / %d genotypes", nrow(gp), nrow(gpn)),
         e = est(f_prof, PTEN, vcov. = vcovCL(f_prof, cluster = gp$model, type = "HC1"))),
  row_of(analysis = "Genotype level, unweighted", unit = sprintf("%d genotype medians", nrow(gpn)), e = est(f_geno, PTEN)),
  row_of(analysis = "Genotype level, weighted by n", unit = sprintf("%d genotype medians", nrow(gpn)),
         e = est(lm(iC1 ~ Pten + MYC, gpn, weights = gpn$n), PTEN))))
mixed <- tryCatch({   # lme4 here is linked against a Matrix build missing cholmod_factor_ldetA
  mm <- lme4::lmer(iC1 ~ Pten + MYC + (1 | model), gp); cf <- summary(mm)$coefficients
  row_of(analysis = "Mixed model, genotype random intercept", unit = sprintf("%d profiles / %d genotypes", nrow(gp), nrow(gpn)),
         e = c(estimate = cf[PTEN, 1], se = cf[PTEN, 2], p = 2 * pt(-abs(cf[PTEN, 3]), nrow(gpn) - 3L)))
}, error = function(e) {cat("  (mixed model skipped:", conditionMessage(e), ")\n"); NULL})
if (!is.null(mixed)) primary <- rbind(primary, mixed)
print(primary)
## exact permutation: every way of assigning the Pten label to 15 genotypes
combos <- combn(nrow(gpn), gpn[Pten == TRUE, .N], simplify = FALSE)
X0 <- cbind(1, 0, as.numeric(gpn$MYC)); y <- gpn$iC1
obs_geno <- est(f_geno, PTEN)[["estimate"]]
null_pten <- vapply(combos, function(idx) {
  X <- X0; X[, 2] <- 0; X[idx, 2] <- 1
  coef_of(X, y, 2L)
}, numeric(1))
null_pten <- null_pten[is.finite(null_pten)]
p_exact_pten <- mean(abs(null_pten) >= abs(obs_geno) - 1e-9)
w_pten <- wilcox.test(gpn[Pten == TRUE, iC1], gpn[Pten == FALSE, iC1], exact = TRUE)
min_p_pten <- 2 / choose(nrow(gpn), gpn[Pten == TRUE, .N])
cat(sprintf("\nExact permutation over all %d labellings: observed %+.2f, two-sided p = %.4g\n",
            length(combos), obs_geno, p_exact_pten))
cat(sprintf("Wilcoxon on genotype medians, %d vs %d: p = %.4g (smallest attainable p = %.4g)\n",
            gpn[Pten == TRUE, .N], gpn[Pten == FALSE, .N], w_pten$p.value, min_p_pten))
fwrite(primary, file.path(out, "pten_effect_within_ctnnb1.csv"))

## ---- 3 the 2 x 2 interaction, and how far it is actually supported ---------------------------
f_int_prof <- lm(iC1 ~ Ctnnb1 * Pten + MYC, g)
f_int_geno <- lm(iC1 ~ Ctnnb1 * Pten + MYC, geno)
interaction <- rbindlist(list(
  row_of(analysis = "Profile level, ordinary SE", unit = "153 profiles", e = est(f_int_prof, INT)),
  row_of(analysis = "Profile level, SE clustered by genotype", unit = sprintf("153 profiles / %d genotypes", nrow(geno)),
         e = est(f_int_prof, INT, vcov. = vcovCL(f_int_prof, cluster = g$model, type = "HC1"))),
  row_of(analysis = "Genotype level, unweighted", unit = sprintf("%d genotype medians", nrow(geno)), e = est(f_int_geno, INT)),
  row_of(analysis = "Genotype level, weighted by n", unit = sprintf("%d genotype medians", nrow(geno)),
         e = est(lm(iC1 ~ Ctnnb1 * Pten + MYC, geno, weights = geno$n), INT))))
cat("\n--- 3 the 2 x 2 interaction coefficient ---\n"); print(interaction)
fwrite(interaction, file.path(out, "interaction_estimates.csv"))
## (a) exact stratified permutation: shuffle Pten inside each Ctnnb1 stratum, so the Ctnnb1 main
##     effect and the MYC pattern are preserved and only the interaction is nulled.
pos <- which(geno$Ctnnb1); neg <- which(!geno$Ctnnb1)
cp <- combn(length(pos), sum(geno$Pten[pos]), simplify = FALSE)
cn <- combn(length(neg), sum(geno$Pten[neg]), simplify = FALSE)
Xi <- cbind(1, as.numeric(geno$Ctnnb1), 0, as.numeric(geno$MYC), 0); yi <- geno$iC1
obs_int <- est(f_int_geno, INT)[["estimate"]]
null_int <- unlist(lapply(cp, function(a) vapply(cn, function(b) {
  pten <- numeric(nrow(geno)); pten[pos[a]] <- 1; pten[neg[b]] <- 1
  X <- Xi; X[, 3] <- pten; X[, 5] <- X[, 2] * pten
  coef_of(X, yi, 5L)
}, numeric(1))))
null_int <- null_int[is.finite(null_int)]
p_strat <- mean(abs(null_int) >= abs(obs_int) - 1e-9)
cat(sprintf("\nExact stratified permutation (Pten shuffled inside each Ctnnb1 stratum, %d labellings):\n  observed %+.2f, two-sided p = %.4g\n",
            length(cp) * length(cn), obs_int, p_strat))
## (b) unrestricted permutation of all three gene labels across genotypes. This is the sharp null
##     of no effect of any driver, and in a design with four Ctnnb1-negative genotypes its null
##     spread is set by the very signal under test, so it has little power. Reported, not hidden.
set.seed(27112026L)
B <- 20000L
design <- as.matrix(geno[, .(Ctnnb1, Pten, MYC)])
null_free <- vapply(seq_len(B), function(i) {
  k <- sample.int(nrow(geno))
  d <- design[k, ]
  X <- cbind(1, d[, 1], d[, 2], d[, 3], d[, 1] * d[, 2])
  coef_of(X, yi, 5L)
}, numeric(1))
null_free <- null_free[is.finite(null_free)]
p_free <- (1 + sum(abs(null_free) >= abs(obs_int) - 1e-9)) / (1 + length(null_free))
cat(sprintf("Unrestricted permutation of all three labels (%d usable of %d): p = %.3f, null SD = %.1f\n",
            length(null_free), B, p_free, sd(null_free)))
cat(sprintf("  for comparison the parametric SE is %.1f, so this null is %.1f times wider\n",
            est(f_int_geno, INT)[["se"]], sd(null_free) / est(f_int_geno, INT)[["se"]]))
fwrite(data.table(test = c("Exact permutation, Pten label among Ctnnb1-positive genotypes",
                           "Exact stratified permutation, interaction",
                           "Unrestricted permutation of all three gene labels, interaction",
                           "Wilcoxon, genotype medians, Pten within Ctnnb1-positive"),
                  statistic = c("Pten coefficient", "Ctnnb1:Pten coefficient", "Ctnnb1:Pten coefficient", "rank sum"),
                  observed = c(obs_geno, obs_int, obs_int, NA_real_),
                  labellings = c(length(combos), length(cp) * length(cn), length(null_free), NA_integer_),
                  null_sd = c(sd(null_pten), sd(null_int), sd(null_free), NA_real_),
                  p_two_sided = c(p_exact_pten, p_strat, p_free, w_pten$p.value),
                  smallest_attainable_p = c(NA_real_, NA_real_, NA_real_, min_p_pten)),
       file.path(out, "permutation_tests.csv"))
fwrite(data.table(null = c(null_pten, null_int, null_free),
                  test = rep(c("Pten within Ctnnb1-positive", "Interaction, stratified", "Interaction, unrestricted"),
                             c(length(null_pten), length(null_int), length(null_free)))),
       file.path(out, "permutation_null_draws.csv"))

## ---- 4 what decides the call: reaching the patient lower quartile ----------------------------
tab <- g[, .(reaching = sum(iC1 >= Q1), not = sum(iC1 < Q1)), by = .(target_cell = Ctnnb1 & Pten & !MYC)]
setorder(tab, -target_cell)
ft <- fisher.test(as.matrix(tab[, .(reaching, not)]))
gt <- geno[, .(genotypes = .N, median_at_or_above_Q1 = sum(iC1 >= Q1)), by = .(target_cell = Ctnnb1 & Pten & !MYC)]
setorder(gt, -target_cell)
ftg <- fisher.test(as.matrix(cbind(gt$median_at_or_above_Q1, gt$genotypes - gt$median_at_or_above_Q1)))
cat(sprintf("\n--- 4 reaching patient Q1 = %d ---\nprofiles  %d/%d in Ctnnb1+Pten+no-MYC vs %d/%d elsewhere, Fisher p = %.3g\n",
            Q1, tab$reaching[1], sum(tab[1, .(reaching, not)]), tab$reaching[2], sum(tab[2, .(reaching, not)]), ft$p.value))
cat(sprintf("genotypes %d/%d vs %d/%d by genotype median, Fisher p = %.3g\n",
            gt$median_at_or_above_Q1[1], gt$genotypes[1], gt$median_at_or_above_Q1[2], gt$genotypes[2], ftg$p.value))
fwrite(data.table(level = c("Profile", "Genotype median"),
                  target_cell = c(sprintf("%d/%d", tab$reaching[1], sum(tab[1, .(reaching, not)])),
                                  sprintf("%d/%d", gt$median_at_or_above_Q1[1], gt$genotypes[1])),
                  elsewhere = c(sprintf("%d/%d", tab$reaching[2], sum(tab[2, .(reaching, not)])),
                                sprintf("%d/%d", gt$median_at_or_above_Q1[2], gt$genotypes[2])),
                  fisher_p = c(ft$p.value, ftg$p.value)), file.path(out, "reaching_patient_q1.csv"))

## ---- 5 leave one genotype out ----------------------------------------------------------------
loo <- rbindlist(lapply(geno$model, function(m) {
  gg <- geno[model != m]; gr <- g[model != m]
  pn <- gg[Ctnnb1 == TRUE]
  a <- est(lm(iC1 ~ Pten + MYC, pn), PTEN)
  b <- if (uniqueN(gg[, .(Ctnnb1, Pten)]) == 4L) est(lm(iC1 ~ Ctnnb1 * Pten + MYC, gg), INT) else
    c(estimate = NA_real_, se = NA_real_, p = NA_real_)
  data.table(dropped = m, profiles_dropped = geno[model == m, n],
             pten_estimate = a[["estimate"]], pten_p = a[["p"]],
             interaction_estimate = b[["estimate"]], interaction_p = b[["p"]])
}))
setorder(loo, pten_estimate)
fwrite(loo, file.path(out, "leave_one_genotype_out.csv"))
cat(sprintf("\n--- 5 leave-one-genotype-out (19 refits) ---\nPten within Ctnnb1+: %.1f to %.1f points, largest p = %.3g\n",
            min(loo$pten_estimate), max(loo$pten_estimate), max(loo$pten_p)))
cat(sprintf("Interaction: %.1f to %.1f, largest p = %.3g, not estimable without %d genotype(s)\n",
            min(loo$interaction_estimate, na.rm = TRUE), max(loo$interaction_estimate, na.rm = TRUE),
            max(loo$interaction_p, na.rm = TRUE), sum(is.na(loo$interaction_estimate))))

## ---- 6 adjust for every other driver in the same study ---------------------------------------
others <- c("Cdkn2a", "p53", "Notch1", "Axin1", "KRASG12D")
forms <- list(`Pten + MYC` = "Pten + MYC", `+ Cdkn2a` = "Pten + MYC + Cdkn2a",
              `+ Cdkn2a + Trp53 any` = "Pten + MYC + Cdkn2a + p53",
              `+ Trp53 split null / R172H` = "Pten + MYC + Cdkn2a + p53 + p53R172H",
              `+ every other driver` = paste(c("Pten + MYC", others), collapse = " + "))
adjusted <- rbindlist(lapply(names(forms), function(nm) {
  rhs <- forms[[nm]]
  fg <- lm(as.formula(paste("iC1 ~", rhs)), gpn)
  fp <- lm(as.formula(paste("iC1 ~", rhs)), gp)
  a <- est(fp, PTEN, vcov. = vcovCL(fp, cluster = gp$model, type = "HC1")); b <- est(fg, PTEN)
  fgi <- lm(as.formula(paste("iC1 ~ Ctnnb1 * Pten + MYC +", sub("^Pten \\+ MYC \\+? ?", "", rhs))), geno)
  c_ <- est(fgi, INT)
  data.table(adjustment = nm, terms_genotype_fit = length(coef(fg)) - 1L, residual_df = df.residual(fg),
             pten_clustered_estimate = a[["estimate"]], pten_clustered_p = a[["p"]],
             pten_genotype_estimate = b[["estimate"]], pten_genotype_p = b[["p"]],
             interaction_genotype_estimate = c_[["estimate"]], interaction_genotype_p = c_[["p"]])
}))
fwrite(adjusted, file.path(out, "adjusted_for_other_drivers.csv"))
cat("\n--- 6 after adjusting for the other drivers of the same study ---\n")
print(adjusted[, .(adjustment, pten_clustered_estimate = round(pten_clustered_estimate, 1), pten_clustered_p = signif(pten_clustered_p, 2),
                   pten_genotype_estimate = round(pten_genotype_estimate, 1), pten_genotype_p = signif(pten_genotype_p, 2),
                   interaction_genotype_estimate = round(interaction_genotype_estimate, 1),
                   interaction_genotype_p = signif(interaction_genotype_p, 2))])

## ---- 7 does any of this depend on the panel or on the expression unit? -----------------------
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader); source(file.path(atlas, "gene_order_scores.R")); source(file.path(atlas, "fit_gene_order.R"))
workspace <- normalizePath(file.path(atlas, "../.."))
project <- normalizePath(file.path(workspace, "../../.."))
map <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
data <- load_hcc(project, map)
classes <- c("iC1", "iC2", "iC3")
contrasts <- combn(classes, 2L, simplify = FALSE)
fit_panel <- function(training, length) rbindlist(lapply(contrasts, function(p) find_pairs(training, p, target_pairs = length)))
training <- lapply(data$train, function(d) list(ranks = rank_expression(d$expression), meta = d$meta))
keep <- data$mouse_meta[cohort == "GSE273806" & model_type == "GEMM"]
mouse <- data$mouse[, keep$sample, drop = FALSE]
take <- function(panel, k) panel[, head(.SD, k), by = .(class_a, class_b)]
pairs_full <- fit_panel(training, 30L)
locked <- fread(file.path(atlas, "HCC_learned_gene_pairs.csv"))
stopifnot(identical(take(pairs_full, 20L)[, .(gene_a, gene_b, class_a, class_b)], locked[, .(gene_a, gene_b, class_a, class_b)]))
summarise_scores <- function(s, setting) {
  s <- add_indicators(s)
  sp <- s[Ctnnb1 == TRUE]
  fp <- lm(iC1 ~ Pten + MYC, sp)
  a <- est(fp, PTEN, vcov. = vcovCL(fp, cluster = sp$model, type = "HC1"))
  gg <- s[, .(iC1 = median(iC1)), by = .(model, Ctnnb1, Pten, MYC)]
  b <- est(lm(iC1 ~ Pten + MYC, gg[Ctnnb1 == TRUE]), PTEN)
  c_ <- est(lm(iC1 ~ Ctnnb1 * Pten + MYC, gg), INT)
  data.table(setting = setting, pten_clustered_estimate = a[["estimate"]], pten_clustered_p = a[["p"]],
             pten_genotype_estimate = b[["estimate"]], pten_genotype_p = b[["p"]],
             interaction_genotype_estimate = c_[["estimate"]], interaction_genotype_p = c_[["p"]],
             target_cell_median = gg[Ctnnb1 & Pten & !MYC, median(iC1)], reaching_q1 = s[, mean(iC1 >= Q1)])
}
score_with <- function(panel, setting)
  summarise_scores(cbind(keep[, .(model)], as.data.table(votes(mouse, panel, classes))), setting)
panels <- rbindlist(lapply(c(10L, 20L, 30L), function(k) score_with(take(pairs_full, k), sprintf("%d pairs per contrast", k))))
set.seed(42517L)   # the seed and resampling of check_training_stability.R: these are the published refits
refits <- rbindlist(lapply(seq_len(24L), function(i) {
  sub <- lapply(training, function(d) {
    idx <- d$meta[, .(selected = .I[sample.int(.N, ceiling(.8 * .N))]), by = class]$selected
    list(ranks = d$ranks[, idx, drop = FALSE], meta = d$meta[idx])
  })
  score_with(fit_panel(sub, 20L), sprintf("Refit %02d, 80%% stratified training", i))
}))
units <- fread(file.path(manuscript, "input_unit_audit", "sample_scores.csv"))[cancer == "HCC" & cohort == "GSE273806" & model_type == "GEMM"]
unit_rows <- rbindlist(lapply(unique(units$unit), function(u)
  summarise_scores(units[unit == u, .(model, iC1, iC2, iC3)], paste("Input unit:", u))))
robust <- rbind(panels, refits, unit_rows)
robust[, family := fcase(grepl("^Refit", setting), "Training refit", grepl("^Input unit", setting), "Input unit",
                         default = "Panel length")]
fwrite(robust, file.path(out, "panel_and_unit_robustness.csv"))
cat(sprintf("\n--- 7 %d independent scorings: 3 panel lengths, 24 training refits, 3 expression units ---\n", nrow(robust)))
cat(sprintf("Pten within Ctnnb1+ (clustered): %+.1f to %+.1f points, positive in %d/%d, p < 0.05 in %d/%d\n",
            min(robust$pten_clustered_estimate), max(robust$pten_clustered_estimate),
            sum(robust$pten_clustered_estimate > 0), nrow(robust), sum(robust$pten_clustered_p < .05), nrow(robust)))
cat(sprintf("Pten within Ctnnb1+ (genotype level):  p < 0.05 in %d/%d\n", sum(robust$pten_genotype_p < .05), nrow(robust)))
cat(sprintf("Interaction (genotype level): %+.1f to %+.1f, p < 0.05 in %d/%d\n",
            min(robust$interaction_genotype_estimate), max(robust$interaction_genotype_estimate),
            sum(robust$interaction_genotype_p < .05), nrow(robust)))
cat(sprintf("Target-cell median iC1: %.1f to %.1f (patient Q1 = %d); profiles reaching Q1: %.0f%% to %.0f%%\n",
            min(robust$target_cell_median), max(robust$target_cell_median), Q1,
            100 * min(robust$reaching_q1), 100 * max(robust$reaching_q1)))

## ---- 8 internal coherence: the other two scores and the calls --------------------------------
coh <- rbindlist(lapply(classes, function(s) {
  f <- lm(as.formula(paste(s, "~ Pten + MYC")), gp)
  a <- est(f, PTEN, vcov. = vcovCL(f, cluster = gp$model, type = "HC1"))
  data.table(score = s, pten_estimate_within_ctnnb1 = a[["estimate"]], p = a[["p"]],
             target_cell_median = geno[Ctnnb1 & Pten & !MYC, median(get(s))],
             elsewhere_median = geno[!(Ctnnb1 & Pten & !MYC), median(get(s))])
}))
calls <- g[, .(profiles = .N, iC1 = sum(candidate == "iC1"), iC2 = sum(candidate == "iC2"),
               iC3 = sum(candidate == "iC3")), by = .(target_cell = Ctnnb1 & Pten & !MYC)]
setorder(calls, -target_cell)
fwrite(coh, file.path(out, "effect_on_all_three_scores.csv")); fwrite(calls, file.path(out, "calls_by_target_cell.csv"))
cat("\n--- 8 the same contrast on all three scores, and the calls ---\n"); print(coh); print(calls)

## ---- 9 out of sample: the other studies that carry these genes -------------------------------
ext <- add_indicators(h[cohort != "GSE273806" & model_type %chin% c("GEMM", "GEMM_TOX")])
ext <- ext[Ctnnb1 | Pten | MYC]
pred <- ext[, .(cohort = first(cohort), profiles = .N, observed = median(iC1),
                Ctnnb1 = first(Ctnnb1), Pten = first(Pten), MYC = first(MYC)), by = model]
pred[, `:=`(predicted = predict(f_int_prof, newdata = pred))]
pred[, residual := observed - predicted]
setorder(pred, -predicted)
fwrite(pred, file.path(out, "out_of_sample_group_predictions.csv"))
sp <- suppressWarnings(cor.test(pred$predicted, pred$observed, method = "spearman"))
cat(sprintf("\n--- 9 out of sample: %d groups in %d other studies ---\nSpearman rho = %.2f (p = %.3g), median offset %+.1f points\n",
            nrow(pred), uniqueN(pred$cohort), sp$estimate, sp$p.value, median(pred$residual)))
print(pred[, .(model, cohort, profiles, Ctnnb1, Pten, MYC, predicted = round(predicted, 1), observed, residual = round(residual, 1))])
cat("\nNo study outside GSE273806 carries Ctnnb1 and Pten together, so the key cell has no replication:\n")
print(ext[Ctnnb1 & Pten, .N, by = .(cohort, model)])
shared <- h[model == "Ctnnb1_MYC" & model_type == "GEMM", .(profiles = .N, iC1_median = median(iC1),
            iC1_q1 = quantile(iC1, .25), iC1_q3 = quantile(iC1, .75)), by = cohort]
fwrite(shared, file.path(out, "shared_genotype_across_studies.csv"))
cat("\nCtnnb1+MYC, the only genotype two studies share:\n"); print(shared)
if (nrow(shared) == 2L) {
  a <- h[model == "Ctnnb1_MYC" & model_type == "GEMM" & cohort == shared$cohort[1], iC1]
  b <- h[model == "Ctnnb1_MYC" & model_type == "GEMM" & cohort == shared$cohort[2], iC1]
  cat(sprintf("  Welch t-test between the two studies: difference %+.1f points, p = %.3g\n",
              mean(a) - mean(b), t.test(a, b)$p.value))
}
cat("\nDONE\n")
