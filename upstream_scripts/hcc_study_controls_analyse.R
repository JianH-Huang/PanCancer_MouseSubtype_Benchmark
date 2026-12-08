#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
manuscript <- dirname(dirname(out))
atlas <- dirname(manuscript)
project <- normalizePath(file.path(atlas, "../../../../.."))
sp <- file.path(project, "SP2_PanMouse_HumanSubtype", "atlas_expansion", "integrated")
dest <- file.path(out, "data")
dir.create(dest, showWarnings = FALSE)
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))

classes <- c("iC1", "iC2", "iC3")
scores <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
liver <- read_hcc_control_table(file.path(manuscript, "model_validation", "mouse_tissue_control_scores.csv"))[cancer == "HCC"]
human <- fread(file.path(atlas, "HCC_human_holdout_performance.csv"))
id <- c("cohort", "model", "site", "model_type")
same_scores <- liver[state == "Tumor"][match(scores$sample, sample)]
stopifnot(!anyDuplicated(scores$sample), !anyDuplicated(liver$sample),
          identical(scores$cohort, same_scores$cohort),
          isTRUE(all.equal(as.matrix(scores[, ..classes]), as.matrix(same_scores[, ..classes]))))

cohorts <- liver[, c(list(n = .N), lapply(.SD, median)),
                 by = .(cohort, state), .SDcols = classes]
paired_cohorts <- cohorts[, .N, by = cohort][N == 2L, cohort]
pairs_ic2 <- dcast(cohorts[cohort %chin% paired_cohorts], cohort ~ state,
                   value.var = c("iC2", "n"))
setnames(pairs_ic2, c("iC2_Liver control", "iC2_Tumor", "n_Liver control", "n_Tumor"),
         c("control", "tumour", "n_control", "n_tumour"))
pairs_ic2[, tumour_minus_control := tumour - control]

model_scores <- scores[, c(list(n = .N), lapply(.SD, median)), by = id, .SDcols = classes]
model_scores[, group_call := predict_votes(as.matrix(.SD)), .SDcols = classes]
groups <- melt(model_scores, id.vars = c(id, "n", "group_call"), measure.vars = classes,
               variable.name = "subtype", value.name = "tumour_median", variable.factor = FALSE)
baseline <- melt(cohorts[state == "Liver control"], id.vars = c("cohort", "n"), measure.vars = classes,
                 variable.name = "subtype", value.name = "control_median", variable.factor = FALSE)
setnames(baseline, "n", "n_control")
groups <- merge(groups, baseline, by = c("cohort", "subtype"), all.x = TRUE)
groups <- merge(groups, human[, .(subtype, human_median, human_q25)], by = "subtype")
groups[, `:=`(tumour_minus_patient = tumour_median - human_median,
              tumour_minus_control = tumour_median - control_median)]

# Repeated names use the same atlas group definition with cohort omitted.
keys <- setdiff(id, "cohort")
repeated <- model_scores[, if (uniqueN(cohort) >= 2L) .SD, by = keys]
repeated[, has_control := cohort %chin% paired_cohorts]
setorder(repeated, model, cohort)
repeated[, source := seq_len(.N), by = keys]
replication <- repeated[, .(n_sources = .N, n_with_control = sum(has_control),
                            raw_calls_agree = uniqueN(group_call) == 1L), by = keys]

# Setting sensitivity matches the recorded strain, diet and toxin within study.
# Missing values in these fields cannot establish a match.
metadata <- read_hcc_labels(project)
setting_vars <- c("strain", "Diet", "Toxin")
data_fields <- c("sample", "GSM", setting_vars)
setting <- merge(liver, metadata[, ..data_fields], by = "sample")
bad_values <- c("", "unknown", "na", "n/a", "not recorded")
setting[, (setting_vars) := lapply(.SD, trimws), .SDcols = setting_vars]
recorded <- setting[, Reduce(`&`, lapply(.SD, function(x) !is.na(x) & !tolower(x) %chin% bad_values)),
                    .SDcols = setting_vars]
setting <- setting[recorded]
sex <- fread(file.path(sp, "sample_sex.csv"))[sex %chin% c("male", "female"),
                                             .(cohort = geo_accession, GSM, sex)]
stopifnot(!anyDuplicated(sex, by = c("cohort", "GSM")))
setting <- merge(setting, sex, by = c("cohort", "GSM"), all.x = TRUE)
setting <- merge(setting, scores[, .(sample, model_name = model, model_type, site)], by = "sample", all.x = TRUE)
strata <- c("cohort", "strain", "Diet", "Toxin")
one_sex <- function(x) if (!anyNA(x) && uniqueN(x) == 1L) x[1L] else NA_character_
reference <- setting[state == "Liver control",
                     c(list(n_control = .N, control_sex = one_sex(sex)), lapply(.SD, median)),
                     by = strata, .SDcols = classes][n_control >= 3L]
setting_num <- setting[state == "Tumor",
                       c(list(n_tumour = .N, tumour_sex = one_sex(sex)), lapply(.SD, median)),
                       by = c(strata, "model_name", "site", "model_type"), .SDcols = classes][n_tumour >= 3L]
controls_by_setting <- melt(reference, id.vars = c(strata, "n_control", "control_sex"), measure.vars = classes,
                            variable.name = "subtype", value.name = "control_median", variable.factor = FALSE)
tumours_by_setting <- melt(setting_num, id.vars = setdiff(names(setting_num), classes), measure.vars = classes,
                           variable.name = "subtype", value.name = "tumour_median", variable.factor = FALSE)
matched_settings <- merge(tumours_by_setting, controls_by_setting, by = c(strata, "subtype"))
matched_settings[, `:=`(tumour_minus_control = tumour_median - control_median,
                        documented_same_sex = !is.na(tumour_sex) & !is.na(control_sex) & tumour_sex == control_sex)]

# An external study aligns the two readouts on identical specimens and fixed gene pairs.
meta <- fread(file.path(sp, "new_sampleinfo.csv"))[geo_accession == "GSE174074"]
gse_file <- file.path(sp, "GSE174074_log2.csv.gz")
input <- fread(cmd = paste("gzip -dc", shQuote(gse_file)))
lookup <- file.path(project, "result_pub_pipeline", "StrategyC_HuMo", "capsule-9804119-data", "mouse_human_lookup.rds")
mapped <- symbol_matrix(as.matrix(input[, -1L]), input$symbol, orthologues(lookup, "external_gene_name"), "mouse")
panel <- fread(file.path(atlas, "HCC_learned_gene_pairs.csv"))
panel[, available := gene_a %chin% rownames(mapped) & gene_b %chin% rownames(mapped)]
coverage <- panel[, .(total = .N, measurable = sum(available)), by = .(class_a, class_b)]
stopifnot(nrow(meta) == 24L, setequal(meta$column, colnames(mapped)),
          !any(meta$geo_accession %chin% scores$cohort), all(coverage$measurable == coverage$total))
external <- cbind(meta[, .(GSM, genotype = GENOMTYPE, tissue = type, treatment = Toxin)],
                 as.data.table(votes(mapped[, meta$column, drop = FALSE], panel[available == TRUE], classes)))
stopifnot(setequal(external$genotype, c("WT", "AKT_cMet", "AKT_NRas")),
          all(external[genotype == "WT", tissue] == "Normal"),
          all(external[genotype != "WT", tissue] == "Tumor"))
set.seed(20261127)
draws <- 10000L
mean_draws <- function(x) {
  rowMeans(matrix(sample(x, draws * length(x), replace = TRUE), nrow = draws))
}
contrasts <- rbindlist(lapply(classes, function(subtype) {
  wt_taa <- external[genotype == "WT" & treatment == "TAA", get(subtype)]
  wt_saline <- external[genotype == "WT" & treatment == "None", get(subtype)]
  wt_delta <- mean(wt_taa) - mean(wt_saline)
  wt_draw <- mean_draws(wt_taa) - mean_draws(wt_saline)
  rbindlist(lapply(c("AKT_cMet", "AKT_NRas"), function(arm) {
    taa <- external[genotype == arm & treatment == "TAA", get(subtype)]
    saline <- external[genotype == arm & treatment == "None", get(subtype)]
    delta <- mean(taa) - mean(saline)
    raw <- mean_draws(taa) - mean_draws(saline)
    centered <- raw - wt_draw
    data.table(subtype, arm, contrast = c("Tumour scores", "Relative to WT"),
               estimate = c(delta, delta - wt_delta), wt_shift = wt_delta,
               lower = c(quantile(raw, .025), quantile(centered, .025)),
               upper = c(quantile(raw, .975), quantile(centered, .975)),
               n_taa = length(taa), n_saline = length(saline),
               n_wt_taa = length(wt_taa), n_wt_saline = length(wt_saline))
  }))
}))

for (key in c("pairs_ic2", "groups", "repeated", "replication", "matched_settings",
              "coverage", "external", "contrasts")) {
  fwrite(get(key), file.path(dest, paste0(key, ".csv")))
}
print(pairs_ic2)
print(replication)
print(matched_settings[subtype == "iC2",
                       .(groups = .N, lower = sum(tumour_minus_control < 0)), by = documented_same_sex])
print(contrasts)
cat(sprintf("%d tumours; %d of %d model groups have a within-study liver reference.\n",
            nrow(scores), uniqueN(groups[!is.na(control_median)], by = id), nrow(model_scores)))
