#!/usr/bin/env Rscript
## Apply HCC genotype labels and refresh derived tables from the manifest-scoped tumour scores.
## Use PANCANCER_SD_DIR to select a copy of the supplementary tables for a rebuild.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
sd_dir   <- Sys.getenv("PANCANCER_SD_DIR", file.path(nc_dir, "supplementary_data"))
panels   <- file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark/locked_panels")
tcga_rds <- file.path(project, "../Project_o/drug/PSPH/TCGAplot-main/data2/expdata/LIHC_expr_matrix.rds")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "gene_order_scores.R"))
source(file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/hcc_sample_updates.R"))
rd <- function(f) fread(file.path(sd_dir, f))
wr <- function(x, f) fwrite(x, file.path(sd_dir, f))
num <- function(x, d = 6) { x <- round(x, d); x[!is.na(x) & abs(x) < 1e-9] <- 0; x }

n_groups <- if (split_p53fl) 55L else 54L

classes <- c("iC1", "iC2", "iC3")
hcc <- relabel_p53fl(fread(hcc_input_path("HCC_mouse_sample_scores.csv")))
stopifnot(nrow(hcc) == 315L, hcc[cohort == "This study", .N] == 24L)
akt  <- hcc[cohort == "This study" & model == "AKT_MYC"]
grp_keys <- c("cohort", "model", "site", "model_type")
is_akt <- function(x) x$cohort == "This study" & x$model == "AKT_MYC"
## every group except AKT;MYC and the two p53fl groups must match the existing table
updated <- function(x) is_akt(x) | is_p53fl_group(x)
unchanged <- function(old, new, by, cols, tol = 1e-6) {
  z <- merge(old[!updated(old)], new[!updated(new)], by = by, suffixes = c(".old", ".new"))
  stopifnot(nrow(z) == sum(!updated(old)), nrow(z) == sum(!updated(new)))
  for (k in cols) {
    a <- z[[paste0(k, ".old")]]; b <- z[[paste0(k, ".new")]]
    ok <- if (is.numeric(a)) all(abs(a - b) < tol) else all(a == b)
    if (!isTRUE(ok)) stop("unexpected change in ", k)
  }
}

## ---- 1 manifest and cohort overview ---------------------------------------------------------------
sd0 <- rd("Supplementary_Data_0_Master_Sample_Manifest.csv")
sd0 <- relabel_p53fl(sd0)
sd0[, exclusion_reason := fifelse(atlas_role == "Excluded_uncertain_lesion", "Lesion status uncertain", NA_character_)]
stopifnot(setequal(sd0[cancer == "HCC" & grepl("^Core", atlas_role), sample], hcc$sample))
wr(sd0, "Supplementary_Data_0_Master_Sample_Manifest.csv")

sd7 <- rd("Supplementary_Data_7_Cohort_Overview.csv")
sd7[cancer == "HCC", `:=`(core_mouse_samples = nrow(hcc), excluded_uncertain_samples = sd0[cancer == "HCC" & atlas_role == "Excluded_uncertain_lesion", .N],
                          core_mouse_cohorts = uniqueN(hcc$cohort),
                          core_groups_5tuple = uniqueN(hcc, by = grp_keys), atlas_samples = nrow(hcc),
                          atlas_groups = uniqueN(hcc, by = grp_keys))]
stopifnot(sd7[cancer == "HCC", core_groups_5tuple] == n_groups, sd7[cancer == "HCC", core_mouse_cohorts] == 19L,
          sum(sd7$core_mouse_samples) == sd0[grepl("^Core", atlas_role), .N])
wr(sd7, "Supplementary_Data_7_Cohort_Overview.csv")

## ---- 2 group medians (same calculation as run_gene_order.R) -------------------------------------------
sd2  <- rd("Supplementary_Data_2_SixCancer_ModelAtlas.csv")
old2 <- sd2[cancer == "HCC"]
long <- melt(hcc, measure.vars = classes, variable.name = "subtype", value.name = "score", variable.factor = FALSE)
new2 <- long[, .(samples = .N, score = median(score), q25 = quantile(score, .25), q75 = quantile(score, .75),
                 first = sum(candidate == subtype), tied = sum(candidate == "Tie")), by = c(grp_keys, "subtype")]
new2 <- merge(new2, unique(old2[, .(subtype, human_median)]), by = "subtype")
new2[, rank_for_subtype := frank(-round(score, 8L), ties.method = "min"), by = .(site, subtype)]
new2[, rank_within_model := frank(-round(score, 8L), ties.method = "min"), by = grp_keys]
new2[, `:=`(cancer = "HCC", human_q25 = NA_real_, human_q75 = NA_real_)]
setorder(new2, site, subtype, rank_for_subtype, cohort, model)
setcolorder(new2, names(sd2))
unchanged(old2, new2, c("subtype", grp_keys), c("samples", "score", "q25", "q75", "first", "tied", "rank_within_model"))
sd2 <- rbind(new2, sd2[cancer != "HCC"])
wr(sd2, "Supplementary_Data_2_SixCancer_ModelAtlas.csv")

## ---- 3 HCC candidate pools and rank stability (same calculation as run_v7_final_audit.R) ---------------
sd1 <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
stopifnot(identical(sd1$subtype[1:3], classes), !any(is_akt(sd1)))      # AKT;MYC is never a displayed top group
sd4 <- rd("Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv")
stopifnot(!any(is_akt(sd4)))                                            # so the expression programmes do not change
pool_of <- function(st) sd2[cancer == "HCC" & subtype == st & samples >= 3L]
stopifnot(nrow(pool_of("iC1")) == n_groups - 1L)

sd1c <- rd("Supplementary_Data_1c_TiedTopModels_And_RankStability.csv")
set.seed(2026)
for (st in classes) {
  pool <- pool_of(st)
  vec  <- lapply(seq_len(nrow(pool)), function(g) merge(hcc, pool[g, ..grp_keys], by = grp_keys)[[st]])
  stopifnot(identical(lengths(vec), pool$samples))
  boot <- sapply(vec, function(v) replicate(2000L, median(sample(v, length(v), replace = TRUE))))
  at   <- abs(boot - apply(boot, 1L, max)) < 1e-9
  pool[, `:=`(strict = round(100 * colMeans(at & rowSums(at) == 1L), 1), tied1 = round(100 * colMeans(at), 1))]
  top  <- pool[abs(score - max(score)) < 1e-6]
  stopifnot(setequal(top$model, sd1c[cancer == "HCC" & subtype == st, model]))
  for (i in seq_len(nrow(top))) {
    nxt <- pool[cohort != top$cohort[i]][order(-score, cohort, model)][1L]
    sd1c[cancer == "HCC" & subtype == st & cohort == top$cohort[i] & model == top$model[i],
         `:=`(boot_strict_top1_pct = top$strict[i], boot_tied_or_top1_pct = top$tied1[i],
              leave_cohort_out_top1 = sprintf("%s:%s (n=%d, score=%.2f)", nxt$cohort, nxt$model, nxt$samples, nxt$score))]
  }
}
wr(sd1c, "Supplementary_Data_1c_TiedTopModels_And_RankStability.csv")

sd1b <- rd("Supplementary_Data_1b_WinnersCurse_Sensitivity.csv")
set.seed(2026)
for (st in classes) {
  r <- sd1[cancer == "HCC" & subtype == st]; pool <- pool_of(st); K <- nrow(pool)
  n_pass <- sum((pool$score - r$primary_normal_score >= 20 - 1e-9) & (pool$score - r$human_median >= -20 - 1e-9))
  n_q25  <- sum(pool$score >= r$human_q25 - 1e-9)
  hit    <- function(n) round(if (n == 0L) 0 else 1 - choose(K - n, 6) / choose(K, 6), 4)
  sd1b[cancer == "HCC" & subtype == st,
       `:=`(K_eligible_groups = K, n_groups_passing_20_20_fixed_ref = n_pass, obs_pool_max_score = round(max(pool$score), 2),
            k6_median_max_score = round(median(replicate(2000L, max(sample(pool$score, 6L, replace = FALSE)))), 2),
            k6_exact_prob_pass_20_20 = hit(n_pass), k6_exact_prob_reach_q25 = hit(n_q25),
            note = sprintf("Exact hypergeometric from K=%d eligible primary/orthotopic groups (n>=3; fixed primary ref)", K))]
}
wr(sd1b, "Supplementary_Data_1b_WinnersCurse_Sensitivity.csv")

## ---- 4 liver-reference tables (same calculation as Fig_HCC_Study_Controls/analyse.R) --------------------
## run_v8_review_revision.R then adds the matched references and ranks
med <- hcc[, c(list(n = .N), lapply(.SD, median)), by = grp_keys, .SDcols = classes]
med[, group_call := predict_votes(as.matrix(.SD)), .SDcols = classes]
med <- melt(med, id.vars = c(grp_keys, "n", "group_call"), measure.vars = classes, variable.name = "subtype",
            value.name = "tumour_median", variable.factor = FALSE)
g6 <- compiled_groups(rd("Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv"))
unchanged(g6, med[g6[, .(cohort, model, site, model_type, subtype)], on = c(grp_keys, "subtype")],
          c("subtype", grp_keys), c("n", "group_call", "tumour_median"))
g6[med, on = c(grp_keys, "subtype"), `:=`(n = i.n, group_call = i.group_call, tumour_median = i.tumour_median)]
g6[, `:=`(tumour_minus_patient = tumour_median - human_median, tumour_minus_control = tumour_median - control_median)]
g6[, rank_by_tumour_score := frank(-tumour_median, ties.method = "min"), by = subtype]
g6[, rank_by_same_study_delta := frank(-tumour_minus_control, ties.method = "min"), by = subtype]
g6[, vs_human_q25 := fcase(tumour_median > human_q25 + 1e-9, "above",
                           abs(tumour_median - human_q25) <= 1e-9, "equal", default = "below")]
stopifnot(nrow(g6) == 54L, g6[is_akt(g6), all(n == nrow(akt))])
wr(g6, "Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv")

own  <- hcc[cohort == "This study"]
sd6d <- rd("Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv")
i <- sd6d[, which(cohort == "This study" & contrast == "iC2_tumour_vs_control")]
stopifnot(length(i) == 1L)
sd6d[, `:=`(n_tumour = as.integer(n_tumour), tumour = as.numeric(tumour))]
sd6d[i, `:=`(n_tumour = nrow(own), tumour = median(own$iC2), estimate = median(own$iC2) - as.numeric(control))]
wr(sd6d, "Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv")

## ---- 5 beta-catenin group scores (same calculation as compare_wnt_programme.R) --------------------------
d <- load_hcc(project, map_file)
targets <- intersect(c("GLUL", "LGR5", "AXIN2", "NOTUM", "TBX3", "RHBG", "SLC1A2", "ODAM", "CYP2E1"), rownames(d$mouse))
stopifnot(length(targets) == 7L, setequal(colnames(d$mouse), hcc$sample))
rk  <- apply(d$mouse, 2L, function(x) rank(x, ties.method = "average") / length(x))
wnt <- merge(data.table(sample = colnames(rk), wnt_rank = colMeans(rk[targets, , drop = FALSE])), hcc, by = "sample")
grp <- wnt[model_type %chin% c("GEMM", "GEMM_TOX"),
           .(profiles = .N, wnt_rank = median(wnt_rank), iC1 = median(iC1), iC3 = median(iC3)),
           by = .(cohort, model)][profiles >= 3L][order(-wnt_rank)]
upstream <- fread(file.path(base_dir, "manuscript/integration_2026-11-27/genotype_validation/mouse_wnt_by_group.csv"))
unchanged(upstream, grp, c("cohort", "model"), c("profiles", "wnt_rank", "iC1", "iC3"))
stopifnot(nrow(grp) == if (split_p53fl) 44L else 43L)
grp[, wnt_rank := num(wnt_rank)]
wr(grp, "Supplementary_Data_10f_BetaCatenin_GroupScores.csv")

## ---- 6 HCC taxonomies -----------------------------------------------------------------------------------
## The locked panels are scored again. No panel is retrained.
raw <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))
map <- orthologues(map_file, "external_gene_name")
mm  <- symbol_matrix(raw[, hcc$sample, drop = FALSE], rownames(raw), map, "mouse")
slug <- c(`TCGA iCluster` = "HCC", Hoshida = "HCC_Hoshida", `Müller HuMo` = "HCC_HuMo",
          `Lee Survival` = "HCC_LeeSurvival", `Woo CC-like` = "HCC_WooCCLike")
panel_of <- lapply(slug, function(s) fread(file.path(panels, paste0(s, "_learned_gene_pairs.csv"))))
new11c <- rbindlist(lapply(names(slug), function(tx) {
  p <- panel_of[[tx]]; cl <- sort(unique(c(p$class_a, p$class_b)))
  stopifnot(all(c(p$gene_a, p$gene_b) %chin% rownames(mm)))
  v <- votes(mm, p, cl)
  x <- melt(cbind(hcc[, .(sample, cohort, model, model_type)], as.data.table(v), call = predict_votes(v)),
            measure.vars = cl, variable.name = "subtype", value.name = "score", variable.factor = FALSE)
  x[, .(samples = .N, score_median = round(median(score), 2), q25 = round(quantile(score, .25), 2),
        q75 = round(quantile(score, .75), 2), first_calls = sum(call == subtype)),
    by = .(cohort, model, model_type, subtype)][, taxonomy := tx]
}))
sd11c <- rd("Supplementary_Data_11c_HCC_MultiTaxonomy_ModelAtlas.csv")
by11  <- c("taxonomy", "subtype", "cohort", "model", "model_type")
cols  <- c("samples", "score_median", "q25", "q75", "first_calls")
unchanged(sd11c, new11c, by11, cols)
## keep the existing row order; the p53fl groups take the place of the merged label
base_label <- function(x) fifelse(is_p53fl_group(x), P53FL_MERGED, x$model)
pos11 <- sd11c[, .(taxonomy, subtype, cohort, base = base_label(sd11c), model_type, pos = .I)]
pos11 <- pos11[, .(pos = min(pos)), by = .(taxonomy, subtype, cohort, base, model_type)]
new11c[, base := base_label(new11c)]
new11c <- merge(new11c, pos11, by = c("taxonomy", "subtype", "cohort", "base", "model_type"))[order(pos, model)]
sd11c <- new11c[, names(sd11c), with = FALSE]
stopifnot(nrow(sd11c) == 14L * n_groups, sd11c[is_akt(sd11c), all(samples == nrow(akt))])
wr(sd11c, "Supplementary_Data_11c_HCC_MultiTaxonomy_ModelAtlas.csv")

## Top groups over all cohorts pool GEMM and GEMM_TOX, as before. AKT;MYC exists only as GEMM, so it would
## have to exceed the current top score to change Supplementary Data 11.
sd11 <- rd("Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")
chk  <- merge(sd11[, .(taxonomy, subtype, top_cohort, top_model, mouse_T_median)],
              sd11c[is_akt(sd11c), .(taxonomy, subtype, score_median)], by = c("taxonomy", "subtype"))
stopifnot(nrow(chk) == 14L, !any(chk$top_cohort == "This study" & chk$top_model == "AKT_MYC"),
          all(chk$score_median < chk$mouse_T_median))
chk2 <- merge(sd11[, .(taxonomy, subtype, mouse_T_median)], sd11c[is_p53fl_group(sd11c)], by = c("taxonomy", "subtype"))
stopifnot(nrow(chk2) == 14L * (1L + split_p53fl), all(chk2$score_median < chk2$mouse_T_median))

## held-out patient scores for the percentiles without GSE273806
h_all  <- readRDS(tcga_rds)
t_cols <- colnames(h_all)[substr(colnames(h_all), 14L, 15L) == "01"]
t_cols <- t_cols[!duplicated(substr(t_cols, 1L, 12L))]
lihc   <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "LIHC")))
humo   <- as.data.table(openxlsx::read.xlsx(file.path(project, "result_pub_pipeline/StrategyC_HuMo/humo.xlsx")))
humo   <- humo[tolower(species) == "human" & !is.na(humo),
               .(patient = substr(as.character(ID), 1L, 12L), class = paste0("HuMo", as.integer(humo)))]
labels <- list(
  Hoshida        = lihc[Hoshida %in% c("1", "2", "3"), .(patient, class = paste0("S", Hoshida))],
  `Müller HuMo`  = humo[!duplicated(patient)],
  `Lee Survival` = lihc[NCIP %chin% c("A", "B"), .(patient, class = paste0("Lee_", NCIP))],
  `Woo CC-like`  = lihc[`CC-like` %chin% c("CCL", "HCC"), .(patient, class = `CC-like`)])
held <- lapply(names(labels), function(tx) {
  l <- copy(labels[[tx]])[!is.na(class) & nzchar(class)]
  l[, sample := t_cols[match(patient, substr(t_cols, 1L, 12L))]]
  l <- split_patients(l[!is.na(sample) & !duplicated(patient)], seed = 51423)[split == "holdout"]
  p <- panel_of[[tx]]; cl <- sort(unique(l$class))
  cbind(l[, .(reference = class)], as.data.table(votes(h_all[unique(c(p$gene_a, p$gene_b)), l$sample, drop = FALSE], p, cl)))
})
names(held) <- names(labels)
held[["TCGA iCluster"]] <- fread(file.path(base_dir, "HCC_human_holdout_scores.csv"))

TIE <- 0.0051                                         # mouse medians are stored to two decimals, so equal scores can differ slightly
old11d <- rd("Supplementary_Data_11d_HCC_MultiTaxonomy_NoGSE273806.csv")
new11d <- copy(old11d)[, no273_tied_groups := ""]
for (j in seq_len(nrow(new11d))) {
  tx <- new11d$taxonomy[j]; st <- new11d$subtype[j]
  ## Ties: keep the group shown in Supplementary Data 11 if it is one of them; otherwise take the first by
  ## cohort and then model name. Every tied group is listed in no273_tied_groups.
  best <- sd11c[taxonomy == tx & subtype == st & cohort != "GSE273806" & samples >= 3L][order(-score_median, cohort, model)]
  best <- best[score_median == score_median[1L]]
  shown <- best[cohort == new11d$all_top_cohort[j] & model == new11d$all_top_model[j]]
  top  <- if (nrow(shown)) shown[1L] else best[1L]
  set(new11d, j, "no273_tied_groups", if (nrow(best) > 1L) best[, paste(sprintf("%s:%s (n=%d)", cohort, model, samples), collapse = " | ")] else "")
  hv  <- held[[tx]][reference == st][[st]]
  set(new11d, j, c("no273_top_cohort", "no273_top_model"), list(top$cohort, top$model))
  set(new11d, j, "no273_n", top$samples)
  set(new11d, j, c("no273_mT", "no273_dTN", "no273_ecdf_pct"),
      list(top$score_median, round(top$score_median - new11d$mouse_N[j], 2), round(100 * mean(hv <= top$score_median + TIE), 1)))
}
## the percentile depends only on the score, so it must be unchanged wherever the top score is unchanged
same <- abs(old11d$no273_mT - new11d$no273_mT) < 1e-6
stopifnot(sum(same) >= 10L, all(abs(old11d$no273_ecdf_pct - new11d$no273_ecdf_pct)[same] < 1e-6),
          all(abs(old11d$no273_dTN - new11d$no273_dTN)[same] < 0.011))
new11d[same, no273_dTN := old11d$no273_dTN[same]]
wr(new11d, "Supplementary_Data_11d_HCC_MultiTaxonomy_NoGSE273806.csv")

## SD11 percentiles: the share of held-out patients who score no higher than the top mouse group. The earlier values
## missed a patient with the same score as the mouse group in two rows: TCGA iC3 (52.6, now 57.9, as in SD1) and
## Hoshida S3 (25.0, now 29.2, as in SD11d). Recalculating with a tolerance changes no other row.
pct <- vapply(seq_len(nrow(sd11)), function(j) {
  h <- held[[sd11$taxonomy[j]]]; round(100 * mean(h[reference == sd11$subtype[j]][[sd11$subtype[j]]] <= sd11$mouse_T_median[j] + TIE), 1)
}, numeric(1))
moved <- sd11[abs(pct - mouse_ecdf_pct) > 0.051, paste(taxonomy, subtype)]
stopifnot(!anyNA(pct), all(moved %chin% c("TCGA iCluster iC3", "Hoshida S3")))
sd11[, mouse_ecdf_pct := pct]
wr(sd11, "Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")

## SD0b: every HCC label that differs from the shared sample sheet, with the GEO evidence
lab1 <- read_hcc_labels(project)
sd0b <- fread(file.path(hcc_label_files, "label_history.csv"))
# Original values were retained in the GEO audit. Verify every corrected value
# against the canonical export before including it in the provenance table.
for (field_name in unique(sd0b$field)) {
  fields <- sd0b[field == field_name]
  idx <- match(fields$sample, lab1$sample)
  actual <- as.character(lab1[[field_name]][idx])
  stopifnot(!anyNA(idx), all(lab1$GSM[idx] == fields$GSM),
            identical(fifelse(is.na(actual), "None", actual), fields$value_used))
}
if (split_p53fl) sd0b <- rbind(sd0b, data.table(
  sample = names(P53FL_SPLIT), GSM = lab1$GSM[match(names(P53FL_SPLIT), lab1$sample)], cohort = "GSE273806", field = "model group",
  original_value = P53FL_MERGED, value_used = unname(P53FL_SPLIT), basis = "GEO: p53fl HET and p53fl HOM are separate groups"))
sd0b[, in_HCC_tumour_set := sample %chin% hcc$sample]
stopifnot(nrow(sd0b) == 40L + 14L * split_p53fl, !anyNA(sd0b$basis), !anyNA(sd0b$GSM), all(sd0b$original_value != sd0b$value_used))
setorder(sd0b, cohort, field, sample)
wr(sd0b, "Supplementary_Data_0b_HCC_LabelCorrections.csv")
print(new11d[!same, .(taxonomy, subtype, no273_top_cohort, no273_top_model, no273_n, no273_mT, no273_ecdf_pct)])
cat(sprintf("\nHCC profiles %d; core profiles %d; AKT;MYC n = %d, medians %s.\n", nrow(hcc), sum(sd7$core_mouse_samples),
            nrow(akt), paste(akt[, sapply(.SD, median), .SDcols = classes], collapse = " / ")))
