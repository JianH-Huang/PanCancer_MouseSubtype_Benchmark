#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
## GSE273806 genotype analysis: Pten, MYC, AAV-Cre dose and sex (Fig. 5, Supplementary Fig. 4c, SD10b-d, 10g-j, SD11).
## Run after apply_hcc_updates.R and before run_v8_review_revision.R. Writes only to the supplementary tables.
##
## Dose limits what this analysis can show. Among Ctnnb1-positive, MYC-positive genotypes, every Pten-deleted
## genotype received the ultra-low AAV-Cre dose and every Pten-intact genotype received the low dose, so the
## two cannot be separated. The permutation tests assume that genotypes can be exchanged within MYC strata.
## Dose breaks this assumption, so their P values describe how extreme the observed arrangement is and do not
## show an effect of Pten. SD10h gives the design for each tumour and SD10i the comparisons by dose.
##
## Two genotypes include both sexes. One of them differs greatly by sex, but its males and females come from
## different cohorts, so this is not evidence of a sex effect (SD10j). The groups are not split by sex because
## the difference was found after the analysis. Section 5 repeats the Pten comparison with males only.
##
## Environment variables: PANCANCER_SD_DIR (folder of tables to update); HCC_P53FL=merged (earlier label).
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
sd_dir   <- Sys.getenv("PANCANCER_SD_DIR", file.path(nc_dir, "supplementary_data"))
helpers  <- file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers")
geo_dir  <- file.path(project, "SP2_PanMouse_HumanSubtype/atlas_expansion/geo_meta")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
for (f in c("read_expression.R", "fit_gene_order.R", "gene_order_scores.R", "hcc_sample_updates.R")) source(file.path(helpers, f))
rd <- function(f) fread(file.path(sd_dir, f))
wr <- function(x, f) {                                # the same rounding as run_v8_review_revision.R
  x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]
  for (k in num) set(x, j = k, value = { v <- x[[k]]; s <- abs(v) >= 1e-3 | v == 0 | is.na(v); w <- signif(v, 6); w[s] <- round(v[s], 6); w[!is.na(v) & abs(v) < 1e-9] <- 0; w })
  fwrite(x, file.path(sd_dir, f))
}
EPS <- 1e-9
classes <- c("iC1", "iC2", "iC3")
GENES <- c("Ctnnb1", "MYC", "Pten", "Cdkn2a", "Cdkn1a", "p53", "Notch1", "Axin1", "KRASG12D")
add_genes <- function(d) { for (g in c(GENES, "p53R172H")) d[, (g) := grepl(g, model, fixed = TRUE)]; d[] }

## ---- 1 tumours, genotypes and design --------------------------------------------------------------------
q25 <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")[cancer == "HCC" & subtype == "iC1", human_q25]
hcc <- relabel_p53fl(fread(hcc_input_path("HCC_mouse_sample_scores.csv")))
g   <- add_genes(hcc[cohort == "GSE273806" & model_type == "GEMM"])
design <- read_gse273806_design(geo_dir)
g <- merge(g, design, by = "sample", sort = FALSE)
n_geno <- if (split_p53fl) 21L else 20L
stopifnot(nrow(g) == 153L, uniqueN(g$model) == n_geno, g[, all(aav_cre_dose %chin% c("Low", "Ultra-low"))],
          g[, uniqueN(aav_cre_dose), by = model][, all(V1 == 1L)])
if (split_p53fl) {                                    # the split must follow the GEO groups exactly
  stopifnot(g[model == "Ctnnb1_MYC_p53flHET", .N == 7L && all(grepl("p53fl HET", geo_group))],
            g[model == "Ctnnb1_MYC_p53flHOM", .N == 7L && all(grepl("p53fl HOM", geo_group))])
}
## Recorded sex is checked against Y-linked genes. Xist is not in the count matrix.
Y_LINKED <- c("Ddx3y", "Kdm5d", "Eif2s3y", "Uty")
counts <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))[, g$sample]
stopifnot(all(Y_LINKED %chin% rownames(counts)))
g[, y_linked_cpm := round(unname(colSums(counts[Y_LINKED, ]) / colSums(counts) * 1e6), 2)]
stopifnot(all(g$sex %chin% c("male", "female")), g[, sum(sex == "female")] == 14L,
          g[sex == "female", max(y_linked_cpm)] < g[sex == "male", min(y_linked_cpm)])
cat(sprintf("Y-linked genes (summed CPM): females at most %.2f, males at least %.2f\n",
            g[sex == "female", max(y_linked_cpm)], g[sex == "male", min(y_linked_cpm)]))
rm(counts)
geno <- g[, c(.(n = .N, n_male = sum(sex == "male"), n_female = sum(sex == "female"), iC1 = median(iC1), iC2 = median(iC2), iC3 = median(iC3),
                reach = mean(iC1 >= q25), iC1_calls = sum(candidate == "iC1")),
              lapply(.SD, first)), by = model, .SDcols = c(GENES, "p53R172H", "aav_cre_dose")]
## Monte Carlo draws depend on row order, so use the order of the source table and break ties as it did
src <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))[cohort == "GSE273806" & model_type == "GEMM", unique(model)]
geno[, src_pos := match(fifelse(model %chin% P53FL_SPLIT, P53FL_MERGED, model), src)]
setorder(geno, src_pos, model); setorder(geno, -iC1); geno[, src_pos := NULL]
pos <- geno[(Ctnnb1)]
stopifnot(nrow(pos) == n_geno - 4L, sum(pos$Pten) == 7L, sum(pos$n) == 129L,
          all((pos$aav_cre_dose == "Ultra-low") == (pos$Pten & pos$MYC)))        # dose = Pten deletion AND MYC
wr(geno, "Supplementary_Data_10g_GSE273806_GenotypeMedians.csv")
wr(g[order(model, sample), .(sample, GSM, geo_group, atlas_model = model, aav_cre_dose, sex, y_linked_cpm, Ctnnb1, MYC, Pten, iC1, iC2, iC3)],
   "Supplementary_Data_10h_GSE273806_TumourDesign.csv")

## ---- 2 permutation tests ----------------------------------------------------------------------------------
pten_coef <- function(p, myc, y) .lm.fit(cbind(1, p, myc), y)$coefficients[2L]
myc <- as.numeric(pos$MYC); y <- pos$iC1; obs <- pten_coef(as.numeric(pos$Pten), myc, y)
choose_in <- function(idx, k) if (length(idx) == 1L) list(idx[seq_len(k)]) else combn(idx, k, simplify = FALSE)
a <- which(pos$MYC); b <- which(!pos$MYC)
sa <- choose_in(a, sum(pos$Pten[a])); sb <- choose_in(b, sum(pos$Pten[b]))
label <- function(i, n) { p <- numeric(n); p[i] <- 1; p }
over_strata <- function(stat) unlist(lapply(sa, function(i) vapply(sb, function(j) stat(label(c(i, j), nrow(pos))), numeric(1))))
null_myc <- over_strata(function(p) pten_coef(p, myc, y))
null_all <- apply(combn(nrow(pos), sum(pos$Pten)), 2L, function(i) pten_coef(label(i, nrow(pos)), myc, y))
ya <- pos$iC1[a]; pa <- pos$Pten[a]; d_obs <- mean(ya[pa]) - mean(ya[!pa])
null_pos <- vapply(combn(length(a), sum(pa), simplify = FALSE), function(i) mean(ya[i]) - mean(ya[-i]), numeric(1))
int_coef <- function(cc, p, m) .lm.fit(cbind(1, cc, p, m, cc * p), geno$iC1)
cc0 <- as.numeric(geno$Ctnnb1); mm0 <- as.numeric(geno$MYC); int_obs <- int_coef(cc0, as.numeric(geno$Pten), mm0)$coefficients[5L]
int_null <- function(key) {
  sets <- lapply(split(seq_len(nrow(geno)), key), function(i) choose_in(i, sum(geno$Pten[i])))
  apply(do.call(expand.grid, lapply(sets, seq_along)), 1L, function(r)
    int_coef(cc0, label(unlist(Map(function(s, k) s[[k]], sets, r)), nrow(geno)), mm0)$coefficients[5L])
}
null_int <- int_null(paste(geno$Ctnnb1, geno$MYC)); null_int_c <- int_null(geno$Ctnnb1)
set.seed(27112026L)
dm <- as.matrix(geno[, .(Ctnnb1, Pten, MYC)])
null_free <- vapply(seq_len(20000L), function(i) {
  z <- dm[sample.int(nrow(geno)), ]; f <- int_coef(z[, 1], z[, 2], z[, 3])
  if (f$rank < 5L) NA_real_ else f$coefficients[5L]
}, numeric(1))
null_free <- null_free[is.finite(null_free)]
ext <- function(null, o) sum(abs(null) >= abs(o) - EPS)
row <- function(test, statistic, o, null) data.table(test, statistic, observed = o, labellings = length(null),
                                                     n_as_extreme = ext(null, o), p_two_sided = ext(null, o) / length(null))
adj <- "MYC-adjusted coefficient"
perm <- rbind(row("Pten, stratified by MYC", adj, obs, null_myc),
              row("Pten, not stratified by MYC", adj, obs, null_all),
              row("Pten, MYC-positive genotypes only", "Difference in means", d_obs, null_pos),
              row("Ctnnb1 x Pten, stratified by Ctnnb1 and MYC", adj, int_obs, null_int),
              row("Ctnnb1 x Pten, stratified by Ctnnb1 only", adj, int_obs, null_int_c))
perm <- rbind(perm, data.table(test = "Ctnnb1 x Pten, unrestricted (20,000 draws)", statistic = adj, observed = int_obs,
                               labellings = length(null_free), n_as_extreme = NA,
                               p_two_sided = (1 + ext(null_free, int_obs)) / (1 + length(null_free))))
perm[, interpretation := "Descriptive: AAV-Cre dose differed between genotypes, so they were not exchangeable"]
stopifnot(perm$labellings[1] == choose(length(a), sum(pa)) * choose(length(b), sum(pos$Pten[b])),
          perm$labellings[2] == choose(nrow(pos), 7))
wr(perm, "Supplementary_Data_10b_Pten_PermutationTests.csv")
wr(rbind(data.table(test = "interaction_unrestricted", value = null_free),
         data.table(test = "pten_myc_stratified", value = null_myc),
         data.table(test = "interaction_ctnnb1_myc_stratified", value = null_int)),
   "Supplementary_Data_10d_Pten_NullDistributions.csv")
print(perm)

## ---- 3 sensitivity of the MYC-adjusted difference ------------------------------------------------------------
## These checks vary the panel, training set, expression unit and genotypes. None of them separates Pten from dose.
fit_pten <- function(d) {
  x <- add_genes(copy(d))[(Ctnnb1), .(iC1 = median(iC1)), by = .(model, Pten, MYC)]
  pten_coef(as.numeric(x$Pten), as.numeric(x$MYC), x$iC1)
}
d <- load_hcc(project, map_file)
keep <- merge(d$mouse_meta[cohort == "GSE273806" & model_type == "GEMM", .(sample)], g[, .(sample, model)], by = "sample", sort = FALSE)
stopifnot(nrow(keep) == 153L)
mouse <- d$mouse[, keep$sample, drop = FALSE]
training <- lapply(d$train, function(x) list(ranks = rank_expression(x$expression), meta = x$meta))
fit_panel <- function(tr, k) rbindlist(lapply(combn(classes, 2L, simplify = FALSE), function(p) find_pairs(tr, p, target_pairs = k)))
score_with <- function(panel, setting, family) data.table(family, setting,
  estimate = fit_pten(cbind(keep[, .(model)], as.data.table(votes(mouse, panel, classes)))))
full <- fit_panel(training, 30L); first_k <- function(k) full[, head(.SD, k), by = .(class_a, class_b)]
locked <- fread(file.path(dirname(dirname(helpers)), "locked_panels/HCC_learned_gene_pairs.csv"))
stopifnot(identical(first_k(20L)[, .(gene_a, gene_b, class_a, class_b)], locked[, .(gene_a, gene_b, class_a, class_b)]))
lengths_ <- rbindlist(lapply(c(10L, 20L, 30L), function(k) score_with(first_k(k), sprintf("%d pairs per contrast", k), "Panel length")))
set.seed(42517L)
refits <- rbindlist(lapply(seq_len(24L), function(i) {
  sub <- lapply(training, function(x) {
    idx <- x$meta[, .(selected = .I[sample.int(.N, ceiling(.8 * .N))]), by = class]$selected
    list(ranks = x$ranks[, idx, drop = FALSE], meta = x$meta[idx])
  })
  score_with(fit_panel(sub, 20L), sprintf("Refit %02d, 80%% stratified training", i), "Training refit")
}))
units <- fread(file.path(base_dir, "manuscript/input_unit_audit/sample_scores.csv"))[
  cancer == "HCC" & cohort == "GSE273806" & model_type == "GEMM", .(sample, unit, iC1)]
units <- merge(units, g[, .(sample, model)], by = "sample", sort = FALSE)
unit_rows <- rbindlist(lapply(unique(units$unit), function(u) data.table(family = "Input unit", setting = paste("Input unit:", u),
                                                                        estimate = fit_pten(units[unit == u]))))
loo <- rbindlist(lapply(geno$model, function(m) {
  x <- pos[model != m]
  data.table(family = "Drop one genotype", setting = m, estimate = pten_coef(as.numeric(x$Pten), as.numeric(x$MYC), x$iC1))
}))[order(estimate)]
chk <- rbind(lengths_, refits, unit_rows, loo)
## dropping a Ctnnb1-negative genotype, the 20-pair panel and the count unit all repeat the main analysis
chk[, informative := !((family == "Drop one genotype" & setting %chin% geno[Ctnnb1 == FALSE, model]) |
                         setting == "20 pairs per contrast" | setting == "Input unit: Counts")]
stopifnot(nrow(chk) == n_geno + 30L, sum(!chk$informative) == 6L, all(abs(chk[informative == FALSE, estimate] - obs) < 1e-6),
          all(chk$estimate > 0))
wr(chk, "Supplementary_Data_10c_Pten_SensitivityChecks.csv")
rng <- chk[informative == TRUE, range(estimate)]
cat(sprintf("informative checks %d: range %.2f to %.2f; refit median %.2f\n", sum(chk$informative), rng[1], rng[2],
            chk[family == "Training refit", median(estimate)]))

## ---- 4 the same comparison by dose, for iC1 and all 14 HCC classes ---------------------------------------------
sd11  <- rd("Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")
sd11c <- rd("Supplementary_Data_11c_HCC_MultiTaxonomy_ModelAtlas.csv")
tax <- sd11c[cohort == "GSE273806" & model_type == "GEMM" & model %chin% pos$model]
pten_tax <- tax[, {
  o <- match(pos$model, model); stopifnot(!anyNA(o), .N == nrow(pos))
  yy <- score_median[o]; P <- pos$Pten; M <- pos$MYC
  est <- pten_coef(as.numeric(P), myc, yy)
  .(pten_myc_adjusted = est, pten_p_myc_stratified = mean(abs(over_strata(function(p) pten_coef(p, myc, yy))) >= abs(est) - EPS),
    pten_unadjusted_mean_difference = mean(yy[P]) - mean(yy[!P]),
    pten_difference_myc_positive_dose_confounded = mean(yy[P & M]) - mean(yy[!P & M]),
    pten_difference_myc_negative_same_dose = mean(yy[P & !M]) - mean(yy[!P & !M]))
}, by = .(taxonomy, subtype)]
sd11 <- sd11[, setdiff(names(sd11), names(pten_tax)[-(1:2)]), with = FALSE]
sd11 <- merge(sd11, pten_tax, by = c("taxonomy", "subtype"), all.x = TRUE, sort = FALSE)
prior <- c("gse273806_ctnnb1_pten_shift", "gse273806_pten_exact_p_twosided")     # superseded: pooled GEMM and GEMM_TOX
if (all(prior %chin% names(sd11))) sd11[, (prior) := NULL]
stopifnot(nrow(sd11) == 14L, !anyNA(sd11$pten_myc_adjusted), abs(sd11[subtype == "iC1", pten_myc_adjusted] - obs) < 1e-6)
wr(sd11, "Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")

design_cells <- geno[, .(genotypes = .N, tumours = sum(n), mean_of_genotype_median_iC1 = mean(iC1),
                         min_genotype_median_iC1 = min(iC1), max_genotype_median_iC1 = max(iC1),
                         genotype_names = paste(sort(model), collapse = "; ")),
                     by = .(Ctnnb1, MYC, Pten, aav_cre_dose)][order(-Ctnnb1, -MYC, -Pten)]
wr(design_cells, "Supplementary_Data_10i_GSE273806_DoseDesign.csv")
print(design_cells[, -"genotype_names"])
neg <- pos[(!MYC)]
cat(sprintf("MYC-positive (dose and Pten inseparable): %+.2f; MYC-negative (same dose, %d versus %d genotypes): %+.2f; smallest possible exact P %.2f\n",
            d_obs, sum(neg$Pten), sum(!neg$Pten), mean(neg[(Pten), iC1]) - mean(neg[(!Pten), iC1]), 1 / choose(nrow(neg), sum(neg$Pten))))
sg <- sd11[, sign(round(pten_difference_myc_positive_dose_confounded, 6)) == sign(round(pten_difference_myc_negative_same_dose, 6))]
cat(sprintf("Classes whose difference has the same direction in both MYC strata: %d of 14 (not: %s)\n", sum(sg), paste(sd11$subtype[!sg], collapse = ", ")))

## ---- 5 sex ------------------------------------------------------------------------------------------------------
exact_rank_sum <- function(x, y) {                     # two-sided, every way to assign the group labels, average ranks for ties
  r <- rank(c(x, y)); k <- length(x); centre <- k * (length(r) + 1) / 2
  w <- combn(length(r), k, function(i) sum(r[i])); mean(abs(w - centre) >= abs(sum(r[seq_len(k)]) - centre) - EPS)
}
both <- g[, .(m = sum(sex == "male"), f = sum(sex == "female")), by = model][m > 0L & f > 0L, sort(model)]
stopifnot(identical(both, c("Ctnnb1_MYC", "Ctnnb1_MYC_p53R172H_Cdkn2a_Pten")))
by_sex <- rbindlist(lapply(both, function(mm) rbindlist(lapply(classes, function(k) {
  z <- g[model == mm]; a <- z[sex == "male"][[k]]; b <- z[sex == "female"][[k]]
  data.table(genotype = mm, aav_cre_dose = z$aav_cre_dose[1L], subtype = k, n_male = length(a), n_female = length(b),
             median_all = median(z[[k]]), median_male = median(a), median_female = median(b),
             male_minus_female = median(a) - median(b), exact_rank_sum_p = exact_rank_sum(a, b),
             note = "Post hoc, unadjusted; sex and cohort cannot be separated")
}))))
wr(by_sex, "Supplementary_Data_10j_GSE273806_SexComparison.csv")
print(by_sex[, -"note"])
male <- g[(Ctnnb1) & sex == "male", .(iC1 = median(iC1), n = .N), by = .(model, Pten, MYC)]
stopifnot(nrow(male) == nrow(pos), sum(male$n) == 115L)
male_est <- pten_coef(as.numeric(male$Pten), as.numeric(male$MYC), male$iC1)
males_only <- data.table(genotypes = nrow(male), tumours = sum(male$n), pten_myc_adjusted_males = male_est,
                         pten_myc_adjusted_all = obs,
                         difference_myc_positive_males = male[MYC & Pten, mean(iC1)] - male[MYC & !Pten, mean(iC1)],
                         difference_myc_negative_males = male[!MYC & Pten, mean(iC1)] - male[!MYC & !Pten, mean(iC1)])
wr(males_only, "Supplementary_Data_10k_GSE273806_MalesOnly.csv")
print(males_only)
