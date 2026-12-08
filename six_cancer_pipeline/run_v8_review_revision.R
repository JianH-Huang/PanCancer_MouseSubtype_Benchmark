#!/usr/bin/env Rscript
## Analyses added in the 2026-11-30 revision. Writes only to <package>/supplementary_data.
##   1 HCC liver references: the 25 groups with same-study liver (18 have a reference in the original compilation),
##     per-profile table, matched references, paired differences, rank summary, where each study's liver comes from
##     (SD6i), candidate-pool probability by reference (SD1e), HBs-HepR rank check, and how far the counts depend on
##     individual patients and on the patient expression matrix (SD1i, SD6j)
##   2 reads the GSE273806 genotype results written by run_genotype_analysis.R
##   3 beta-catenin target correlation: every stratum, plus the estimate adjusted for Pten
##   4 PDAC cell of origin: exact tests, per cohort and stratified by cohort
##   5 LUAD rank stability with animals resampled as clusters; the two GSE84447 groups are resampled together
##   6 Supplementary-table corrections (SD0, SD1, SD7b, SD13) and the annotation table (SD12)
## Run apply_hcc_updates.R, run_genotype_analysis.R, run_human_calibration.R, run_human_driver_frequencies.R and
## run_expression_programmes.R first.
## PANCANCER_SD_DIR changes the folder of tables to update.
## The shared sampleinfo.xlsx and count matrix are only read.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
sd_dir   <- Sys.getenv("PANCANCER_SD_DIR", file.path(nc_dir, "supplementary_data"))
res_v1   <- file.path(base_dir, "expansion_6cancer_2026-11-29/results")
geo_dir  <- file.path(project, "SP2_PanMouse_HumanSubtype/atlas_expansion/geo_meta")
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "gene_order_scores.R"))
source(file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/hcc_sample_updates.R"))
rd <- function(f) fread(file.path(sd_dir, f))
wr <- function(x, f) {                                # rounds away floating-point residue such as -7e-15
  x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]
  for (k in num) set(x, j = k, value = { v <- x[[k]]; s <- abs(v) >= 1e-3 | v == 0 | is.na(v); w <- signif(v, 6); w[s] <- round(v[s], 6); w[!is.na(v) & abs(v) < 1e-9] <- 0; w })
  fwrite(x, file.path(sd_dir, f))
}
EPS <- 1e-9

## profiles marked as excluded in SD0 are left out of every calculation below
sd0_roles <- rd("Supplementary_Data_0_Master_Sample_Manifest.csv")[cancer == "HCC", .(sample, atlas_role)]
core_hcc  <- sd0_roles[grepl("^Core", atlas_role), sample]
n_core    <- sum(rd("Supplementary_Data_7_Cohort_Overview.csv")$core_mouse_samples)

## ---- 1 HCC liver references ---------------------------------------------------------------------
ctrl <- read_hcc_control_table(file.path(base_dir, "manuscript/model_validation/mouse_tissue_control_scores.csv"))[cancer == "HCC"]
hcc  <- relabel_p53fl(fread(hcc_input_path("HCC_mouse_sample_scores.csv")))[sample %chin% core_hcc]
ss   <- read_hcc_labels(project)
ss[, `:=`(cohort = trimws(geo_accession), type = trimws(type), condition = trimws(condition), GENOMTYPE = trimws(GENOMTYPE))]
raw  <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))
map  <- orthologues(file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds"),
                    "external_gene_name")
panel <- fread(file.path(base_dir, "HCC_learned_gene_pairs.csv"))
genes <- unique(c(panel$gene_a, panel$gene_b))
score_livers <- function(ids) {
  m <- symbol_matrix(raw[, ids, drop = FALSE], rownames(raw), map, "mouse")
  stopifnot(all(genes %chin% rownames(m)))
  data.table(sample = ids, votes(m[genes, , drop = FALSE], panel, c("iC1", "iC2", "iC3")))
}
## Non-tumour livers outside the original compilation: 16 diet-matched and 14 paired peritumour livers are in the
## sample sheet (type P), and 19 are only in the count matrix (EXTRA_LIVERS).
extra_ids <- ss[cohort %chin% c("GSE220575", "GSE243976", "GSE215098") & type == "P" & sample %chin% colnames(raw), sample]
stopifnot(length(extra_ids) == 30L, nrow(EXTRA_LIVERS) == 19L, all(EXTRA_LIVERS$sample %chin% colnames(raw)),
          !any(EXTRA_LIVERS$sample %chin% ss$sample), !any(EXTRA_LIVERS$GSM %chin% ss$GSM))
## reproduce every published control score before scoring anything new
chk <- merge(score_livers(ctrl[state == "Liver control", sample]),
             ctrl[, .(sample, r1 = iC1, r2 = iC2, r3 = iC3)], by = "sample")
stopifnot(nrow(chk) == 77L, chk[, max(abs(iC1 - r1), abs(iC2 - r2), abs(iC3 - r3))] < 1e-8)
## and every tumour score in the six studies that were added, so that tumours and livers use the same data
add_t <- hcc[cohort %chin% ADDED_LIVER_STUDIES]
chk_t <- merge(score_livers(add_t$sample), add_t[, .(sample, r1 = iC1, r2 = iC2, r3 = iC3)], by = "sample")
stopifnot(nrow(chk_t) == 49L, chk_t[, max(abs(iC1 - r1), abs(iC2 - r2), abs(iC3 - r3))] < 1e-8)
livers <- rbind(ctrl[state == "Liver control", .(sample, iC1, iC2, iC3, in_compiled_control = TRUE)],
                score_livers(c(extra_ids, EXTRA_LIVERS$sample))[, in_compiled_control := FALSE])
sheet <- rbind(ss[, .(sample, GSM, cohort, GENOMTYPE, condition)], EXTRA_LIVERS[, .(sample, GSM, cohort)], fill = TRUE)
livers <- merge(livers, sheet, by = "sample")

geo_titles <- function(acc) {
  f <- file.path(geo_dir, paste0(acc, ".txt.gz"))
  if (!file.exists(f)) return(data.table(GSM = character(), geo_title = character()))
  x <- readLines(f, warn = FALSE)
  val <- function(tag) sub("^[^=]+= ?", "", x[startsWith(x, tag)])
  data.table(GSM = val("!Sample_geo_accession"), geo_title = val("!Sample_title"))
}
titles <- rbindlist(lapply(unique(livers$cohort[grepl("^GSE", livers$cohort)]), geo_titles))
chk_g <- merge(EXTRA_LIVERS[, .(GSM, geo_title)], titles, by = "GSM", suffixes = c("_here", "_geo"))
stopifnot(nrow(chk_g) == 14L, chk_g[, all(geo_title_here == geo_title_geo)])       # local GEO files cover three of the five studies
titles <- rbind(titles, EXTRA_LIVERS[!GSM %chin% titles$GSM, .(GSM, geo_title)])
livers <- merge(livers, titles, by = "GSM", all.x = TRUE)
livers[EXTRA_LIVERS, on = "sample", extra_group := i.liver_group]
livers[, liver_group := fcase(
  !is.na(extra_group), extra_group,
  cohort == "GSE215098", "Paired peritumour liver",
  cohort == "This study" & GENOMTYPE == "AKT", "AKT-only liver",
  cohort == "This study" & GENOMTYPE == "Alb-cre", "Alb-Cre liver",
  cohort == "This study", "Wild-type liver",
  cohort == "GSE130668" & condition == "6M_B6-HepR", "HBsAg-negative, 6 months",
  cohort == "GSE130668" & condition == "12M_B6-HepR", "HBsAg-negative, 12 months",
  cohort == "GSE130668" & condition == "6M_HBs-HepR", "HBsAg-positive, 6 months",
  cohort == "GSE130668" & condition == "12M_HBs-HepR", "HBsAg-positive, 12 months",
  cohort == "GSE208279", "Normal liver (CCl4 exposure not stated)",
  cohort == "GSE137407", "Control-diet liver, 48 weeks",
  cohort == "GSE220575" & !in_compiled_control, "Western-diet non-tumour liver",
  cohort == "GSE220575", "Regular-diet liver",
  cohort == "GSE243976" & !in_compiled_control, "DIO-NASH non-tumour parenchyma",
  cohort == "GSE243976", "Chow liver",
  cohort == "GSE261316", "Wild-type FVB liver",
  cohort == "GSE189529", "Untreated normal liver",
  cohort == "GSE173968" & condition == "Tamoxifen", "Tamoxifen liver",
  cohort == "GSE173968", "Tamoxifen, high-fat-diet liver",
  cohort == "GSE216375", "Control-diet liver",
  cohort == "GSE229764", "Wild-type liver",
  default = NA_character_)]
stopifnot(!anyNA(livers$liver_group))

g6 <- compiled_groups(rd("Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv"))
g6 <- g6[, setdiff(names(g6), c("matched_group", "match_basis", "matched_n", "matched_median", "tumour_minus_matched",
                                "rank_by_matched_delta", "rank_only_GSE130668_replaced")), with = FALSE]
stopifnot(nrow(g6) == 54L, uniqueN(g6$cohort) == 8L)
## Seven groups from six studies have same-study liver but no reference in the compilation.
CLS3 <- c("iC1", "iC2", "iC3")
new_m <- hcc[cohort %chin% ADDED_LIVER_STUDIES, c(list(n = .N), lapply(.SD, median)), by = .(cohort, model, site, model_type), .SDcols = CLS3][n >= 3L]
new_m[, group_call := predict_votes(as.matrix(.SD)), .SDcols = CLS3]
new_m <- melt(new_m, measure.vars = CLS3, variable.name = "subtype", value.name = "tumour_median", variable.factor = FALSE)
new_m <- merge(new_m, unique(g6[, .(subtype, human_median, human_q25, human_reliability_flag)]), by = "subtype")
new_m[, `:=`(tumour_minus_patient = tumour_median - human_median,
             vs_human_q25 = fcase(tumour_median > human_q25 + EPS, "above", abs(tumour_median - human_q25) <= EPS, "equal", default = "below"))]
stopifnot(nrow(new_m) == 21L, setequal(new_m$cohort, ADDED_LIVER_STUDIES), !any(new_m$cohort %chin% g6$cohort))
## Reference hierarchy: same-study non-tumour liver that best matches the tumour for animal, age,
## HBsAg status, diet or Cre genotype; otherwise the only same-study liver available.
matched <- rbindlist(list(
  list("GSE130668",  NA_character_, "HBsAg-positive, 12 months", "Matched for age and HBsAg status; histology not reported"),
  list("GSE137407",  NA_character_, "Control-diet liver, 48 weeks", "Only same-study reference; matched for diet and age"),
  list("GSE189529",  NA_character_, "Untreated normal liver", "Only same-study reference; untreated (GEO), whereas tumour-bearing mice received vehicle"),
  list("GSE208279",  NA_character_, "Normal liver (CCl4 exposure not stated)", "Only same-study reference; tumours received CCl4, control exposure not stated"),
  list("GSE220575",  NA_character_, "Western-diet non-tumour liver", "Matched for diet; five livers share animal numbers with the tumours"),
  list("GSE243976",  NA_character_, "DIO-NASH non-tumour parenchyma", "Matched for diet; replicate numbers pair with the tumours"),
  list("GSE261316",  NA_character_, "Wild-type FVB liver", "Only same-study reference; matched for strain and sex"),
  list("GSE205130",  NA_character_, "FVB/N liver", "Only same-study reference; two profiles"),
  list("GSE215098",  NA_character_, "Paired peritumour liver", "Paired by the replicate number in GEO titles; peritumour tissue from the same MYC-transgenic mice"),
  list("GSE215753",  NA_character_, "Untreated healthy liver", "Only same-study reference; untreated mice of the same strain (source article), without AAV"),
  list("GSE242953",  NA_character_, "Untreated healthy liver", "Only same-study reference; untreated wild-type mice"),
  list("GSE276089",  NA_character_, "Non-tumour liver, same AAV-Cre dose", "Same genotype, sex and AAV-Cre dose; three high-dose livers are used only in a sensitivity analysis"),
  list("GSE67790",   NA_character_, "Untreated wild-type liver, 8.5 months", "Same strain, genotype and age, without DEN; GEO describes the exposed samples as liver extract, not tumour"),
  list("This study", "MYC_Alb",     "Alb-Cre liver", "Matched for Cre genotype"),
  list("This study", NA_character_, "Wild-type liver", "Oncogene-free liver; AKT-only livers excluded")))
setnames(matched, c("cohort", "model", "liver_group", "match_basis"))
pick <- function(co, mo) {
  hit <- matched[cohort == co & model %chin% mo]
  if (!nrow(hit)) hit <- matched[cohort == co & is.na(model)]
  stopifnot(nrow(hit) == 1L); hit
}
add_matched <- function(x) {
  x <- copy(x)
  x[, c("matched_group", "match_basis", "matched_n", "matched_median") := {
    h <- pick(cohort, model)
    v <- livers[cohort == .BY$cohort & liver_group == h$liver_group][[subtype]]
    list(h$liver_group, h$match_basis, length(v), median(v))
  }, by = .(cohort, model, subtype)]
  x[, tumour_minus_matched := tumour_median - matched_median][]
}
g6m <- add_matched(g6); g6a <- add_matched(new_m)
g6m[, rank_by_matched_delta := frank(-round(tumour_minus_matched, 6), ties.method = "min"), by = subtype]
## one factor at a time: replace only the GSE130668 reference, all other sources as compiled
only130 <- copy(g6m)[, d := fifelse(cohort == "GSE130668", tumour_minus_matched, tumour_minus_control)]
only130[, rank_only_GSE130668_replaced := frank(-round(d, 6), ties.method = "min"), by = subtype]
g6m <- merge(g6m, only130[, .(subtype, cohort, model, rank_only_GSE130668_replaced)],
             by = c("subtype", "cohort", "model"), sort = FALSE)
## all 25 groups: the main comparison
g25 <- rbind(copy(g6m)[, has_compiled_reference := TRUE], copy(g6a)[, has_compiled_reference := FALSE], fill = TRUE)
setnames(g25, names(SD6C_RANK18), unname(SD6C_RANK18))
g25[, `:=`(rank25_tumour_score = frank(-round(tumour_median, 6), ties.method = "min"),
           rank25_matched_gain = frank(-round(tumour_minus_matched, 6), ties.method = "min")), by = subtype]
setcolorder(g25, c("subtype", "cohort", "model", "site", "model_type", "has_compiled_reference"))
setorder(g25, subtype, cohort, model)
stopifnot(nrow(g25) == 75L, uniqueN(g25$cohort) == 14L, g25[, sum(has_compiled_reference)] == 54L,
          !anyNA(g25$matched_median), g25[(has_compiled_reference), !anyNA(control_median)], g25[!(has_compiled_reference), all(is.na(control_median))])
wr(g25, "Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv")

livers_out <- livers[, .(sample, GSM, geo_title, cohort, liver_group, in_compiled_control, iC1, iC2, iC3)]
setorder(livers_out, cohort, liver_group, sample)
wr(livers_out, "Supplementary_Data_6f_LiverReference_SampleScores.csv")
stopifnot(nrow(livers_out) == 126L, uniqueN(livers_out[, .(cohort, liver_group)]) == 26L)

## The pooled liver reference (77 profiles) with the 16 unpaired livers from the later check added. The high-dose
## GSE276089 livers are left out.
pool_rows <- livers[in_compiled_control == TRUE | (sample %chin% EXTRA_LIVERS$sample & liver_group != "Non-tumour liver, high AAV-Cre dose")]
pooled <- rbind(livers[(in_compiled_control), c(list(n = .N), lapply(.SD, median)), .SDcols = CLS3],
                pool_rows[, c(list(n = .N), lapply(.SD, median)), .SDcols = CLS3])
stopifnot(identical(pooled$n, c(77L, 93L)))
cat("Pooled liver medians (77 profiles / 93 profiles):\n"); print(pooled)

## paired tumour and non-tumour samples; identifiers come from the deposited GEO titles
pair_ids <- rbindlist(lapply(c("GSE220575", "GSE243976", "GSE215098"), function(acc) {
  tt <- geo_titles(acc)[, id := if (acc == "GSE215098") sub("^.*,(?:Tu|Pe)_", "", geo_title, perl = TRUE)     # such as "F replicate 1"
                                else sub("^.*?([0-9]+)\\s*$", "\\1", geo_title, perl = TRUE)]
  tu <- merge(hcc[cohort == acc], ss[, .(sample, GSM)], by = "sample")
  tu <- merge(tu, tt, by = "GSM")[, .(cohort, id, tumour_gsm = GSM, t1 = iC1, t2 = iC2, t3 = iC3)]
  nt <- merge(livers[cohort == acc & in_compiled_control == FALSE, .(GSM, n1 = iC1, n2 = iC2, n3 = iC3)],
              tt[, .(GSM, id)], by = "GSM")
  setnames(nt, "GSM", "non_tumour_gsm")
  merge(tu, nt, by = "id")
}))
pairs <- pair_ids[, .(cohort, pair_id_from_title = id, tumour_gsm, non_tumour_gsm,
                      iC1_diff = t1 - n1, iC2_diff = t2 - n2, iC3_diff = t3 - n3)]
stopifnot(pairs[cohort == "GSE220575", .N] == 5L, pairs[cohort == "GSE243976", .N] == 9L, pairs[cohort == "GSE215098", .N] == 14L,
          !anyDuplicated(pairs$tumour_gsm), !anyDuplicated(pairs$non_tumour_gsm))
wr(pairs, "Supplementary_Data_6g_PairedLiver_Differences.csv")

discordant <- function(a, b) {
  ij <- combn(length(a), 2L); s <- sign(round(a[ij[1, ]] - a[ij[2, ]], 6)) * sign(round(b[ij[1, ]] - b[ij[2, ]], 6))
  c(discordant = sum(s < 0), total = length(s))
}
summarise_refs <- function(x, set, refs) rbindlist(lapply(refs, function(ref) {
  x[, {
    d <- if (ref == "compiled") tumour_minus_control else tumour_minus_matched
    dd <- discordant(tumour_median, d)
    .(reference = ref, group_set = set, n_groups = .N, n_studies = uniqueN(cohort),
      spearman_score_vs_gain = round(cor(tumour_median, d, method = "spearman"), 3),
      discordant_pairs = dd[["discordant"]], total_pairs = dd[["total"]],
      groups_reaching_patient_q25 = sum(tumour_median >= human_q25 - EPS),
      below_reference = sum(d < -EPS), equal_reference = sum(abs(d) <= EPS), above_reference = sum(d > EPS),
      within_one_gene_pair = sum(abs(d) <= 2.5 + EPS),
      meeting_both_criteria = sum(d >= 20 - EPS & tumour_median - human_median >= -20 - EPS))
  }, by = subtype]
}))
## GSE276089 sensitivity analysis: the same tumours against the three high-dose livers
high <- copy(g25)
hd <- livers[liver_group == "Non-tumour liver, high AAV-Cre dose", lapply(.SD, median), .SDcols = CLS3]
high[cohort == "GSE276089", tumour_minus_matched := tumour_median - unlist(hd)[subtype]]
rank_summary <- rbind(
  summarise_refs(g25, "All 25 groups with same-study liver", "matched"),
  summarise_refs(g25[cohort != "This study"], "19 groups from public studies", "matched"),
  summarise_refs(g25[cohort != "GSE67790"], "24 groups, without GSE67790", "matched"),
  summarise_refs(high, "All 25 groups, high-dose liver for GSE276089", "matched"),
  summarise_refs(g25[(has_compiled_reference)], "18 groups with a compiled reference", c("compiled", "matched")),
  summarise_refs(g25[has_compiled_reference & cohort != "This study"], "12 of those groups, from public studies", c("compiled", "matched")))
stopifnot(nrow(rank_summary) == 24L, rank_summary[, all(n_groups == as.integer(sub("^[^0-9]*([0-9]+).*$", "\\1", group_set)))])
wr(rank_summary, "Supplementary_Data_6h_ReferenceSensitivity_Summary.csv")
print(rank_summary[, .(subtype, reference, group_set, n_studies, q25 = groups_reaching_patient_q25, below = below_reference,
                       equal = equal_reference, above = above_reference, one_pair = within_one_gene_pair, both = meeting_both_criteria)])
print(g25[subtype == "iC1"][order(rank25_matched_gain), .(cohort, model, n, tumour_median, matched_median, matched_n, tumour_minus_matched,
                                                          rank25_tumour_score, rank25_matched_gain)][1:12])

## SD6i: for each HCC study in the candidate pool, where its non-tumour liver comes from and how the source describes
## its tumour samples. These 18 studies provide all 54 candidate groups.
audit <- rbindlist(list(
  list("GSE130668", "Sample sheet", "", "Tumour stated", "GEO: liver tumour tissue"),
  list("GSE137407", "Sample sheet", "", "Tumour stated", "GEO: tissue type tumour"),
  list("GSE154514", "None", "GEO lists only tumours, treated with vehicle or inhibitor", "Tumour stated", "GEO: liver tumour"),
  list("GSE181515", "None", "The bulk control samples are tumours; the single-cell profiles were not used", "Tumour stated", "GEO: hepatocellular carcinoma"),
  list("GSE189529", "Sample sheet", "", "Tumour stated", "GEO: HCC"),
  list("GSE205130", "Count matrix only", "MYC-off samples are HCC tissue and were not used as a reference", "Tumour stated", "GEO: hepatocellular carcinoma"),
  list("GSE208279", "Sample sheet", "", "Tumour stated", "GEO sample title: liver tumor"),
  list("GSE215098", "Sample sheet", "Peritumour tissue from the same mice", "Tumour stated", "GEO: HCC tumour tissue"),
  list("GSE215753", "Count matrix only", "The GEO sample records give C57BL/6, but the GEO series and source article (PMC10277895) give FVB/N", "Tumour stated",
       "GEO sample records: liver. The source article says that RNA came from the induced HCCs"),
  list("GSE220575", "Sample sheet", "", "Tumour stated", "GEO sample title: HCC; the study design lists tumour samples"),
  list("GSE242953", "Count matrix only", "", "Tumour stated", "GEO: tumoral liver"),
  list("GSE243976", "Sample sheet", "", "Tumour stated", "GEO: liver tumour"),
  list("GSE261316", "Sample sheet", "", "Tumour stated", "GEO: liver. The abstract of the source article (PMC11582745) calls the samples HCC specimens"),
  list("GSE273806", "None", "All 187 GEO profiles come from HCC models", "Tumour stated", "GEO: liver, with HCC given as the disease; the source article describes tumours"),
  list("GSE276089", "Count matrix only", "Three more livers received a high AAV-Cre dose and are used only in a sensitivity analysis", "Tumour stated", "GEO: liver tumour"),
  list("GSE277664", "None", "The wild-type and knockout samples are both tumours", "Tumour stated", "GEO: liver tumour"),
  list("GSE67790", "Count matrix only", "", "Not confirmed",
       "GEO: liver extract from DEN-treated mice. Tumour dissection is not reported, and we could not read the full source article"),
  list("This study", "Sample sheet", "AKT-only livers are not used as a matched reference", "Laboratory record", "Recorded as tumours by the laboratory (Supplementary Data 0b)")))
setnames(audit, c("cohort", "liver_recorded_in", "note", "tumour_sample_status", "tumour_sample_description"))
grp_n <- hcc[, .N, by = .(cohort, model, site, model_type)][N >= 3L, .(candidate_groups = .N, tumour_profiles = sum(N)), by = cohort]
liv_n <- g25[subtype == "iC1", .(groups_in_fig6a = .N, has_compiled_reference = all(has_compiled_reference),
                                 matched_reference = paste(unique(sprintf("%s (n=%d)", matched_group, matched_n)), collapse = "; ")), by = cohort]
audit <- merge(merge(grp_n, audit, by = "cohort", all = TRUE), liv_n, by = "cohort", all.x = TRUE)
audit[is.na(groups_in_fig6a), `:=`(groups_in_fig6a = 0L, matched_reference = "None")]
audit[, fig6_status := fcase(liver_recorded_in == "None", "No same-study liver", has_compiled_reference == TRUE, "Reference in the original compilation",
                             default = "Reference added later")]
stopifnot(nrow(audit) == 18L, !anyNA(audit$candidate_groups), audit[, sum(candidate_groups)] == 53L + split_p53fl,
          audit[, all((groups_in_fig6a > 0L) == (liver_recorded_in != "None"))], audit[groups_in_fig6a > 0L, all(groups_in_fig6a == candidate_groups)],
          audit[, sum(groups_in_fig6a)] == 25L, setequal(audit[fig6_status == "Reference added later", cohort], ADDED_LIVER_STUDIES))
audit <- audit[order(match(fig6_status, c("Reference in the original compilation", "Reference added later", "No same-study liver")), cohort),
               .(cohort, candidate_groups, tumour_profiles, fig6_status, groups_in_fig6a, matched_reference, liver_recorded_in, note,
                 tumour_sample_status, tumour_sample_description)]
wr(audit, "Supplementary_Data_6i_HCC_SameStudyLiver_Audit.csv")

## SD1e: chance that six random HCC groups include one meeting both iC1 criteria, under four reference rules.
## Twenty-five of the 54 groups have same-study liver. Groups without it always use the fixed pooled reference,
## so every rule except the first mixes references and is a sensitivity analysis.
sd1_ic1 <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")[cancer == "HCC" & subtype == "iC1"]
pool1 <- rd("Supplementary_Data_2_SixCancer_ModelAtlas.csv")[cancer == "HCC" & subtype == "iC1" & samples >= 3L,
                                                             .(cohort, model, site, score)]
pool1 <- merge(pool1, g25[subtype == "iC1", .(cohort, model, site, control_median, matched_median, has_compiled_reference)],
               by = c("cohort", "model", "site"), all.x = TRUE)
stopifnot(nrow(pool1) == 53L + split_p53fl, pool1[, sum(!is.na(matched_median))] == 25L)
fixed <- sd1_ic1$primary_normal_score
pool1[, `:=`(own = !is.na(matched_median), own18 = has_compiled_reference %in% TRUE, public = cohort != "This study", r_fixed = fixed)]
pool1[, `:=`(r_compiled = fcoalesce(control_median, fixed), r_matched18 = fifelse(own18, matched_median, fixed),
             r_matched25 = fcoalesce(matched_median, fixed))]
p6 <- function(k, K) if (K < 6L) NA_real_ else 1 - choose(K - k, 6) / choose(K, 6)
pools <- list("All candidate groups" = pool1, "Groups from public studies" = pool1[(public)],
              "Groups with same-study liver" = pool1[(own)], "Groups from public studies with same-study liver" = pool1[own & public])
rules <- list("Fixed pooled reference for every group" = c("r_fixed", NA),
              "Compiled same-study reference for 18 groups, otherwise fixed" = c("r_compiled", "own18"),
              "Matched same-study reference for the same 18 groups, otherwise fixed" = c("r_matched18", "own18"),
              "Matched same-study reference for all 25 groups with same-study liver, otherwise fixed" = c("r_matched25", "own"))
sd1e <- rbindlist(lapply(names(pools), function(pn) rbindlist(lapply(names(rules), function(rn) {
  d <- copy(pools[[pn]]); r <- rules[[rn]]
  d[, `:=`(gain = score - d[[r[1L]]], uses = if (is.na(r[2L])) FALSE else d[[r[2L]]])]
  d[, hit := gain >= 20 - EPS & score - sd1_ic1$human_median >= -20 - EPS]
  data.table(cancer = "HCC", subtype = "iC1", pool = pn, reference_rule = rn, K_groups = nrow(d),
             groups_using_same_study_reference = sum(d$uses), n_meeting_both_criteria = sum(d$hit),
             n_meeting_using_same_study_reference = sum(d$hit & d$uses), k6_exact_prob = round(p6(sum(d$hit), nrow(d)), 4),
             groups_meeting_criteria = d[(hit)][order(-score, model), paste(sprintf("%s %s", cohort, model), collapse = "; ")])
}))))
sd1b_ic1 <- rd("Supplementary_Data_1b_WinnersCurse_Sensitivity.csv")[cancer == "HCC" & subtype == "iC1"]
stopifnot(sd1e[1L, n_meeting_both_criteria == sd1b_ic1$n_groups_passing_20_20_fixed_ref],
          abs(sd1e[1L, k6_exact_prob] - sd1b_ic1$k6_exact_prob_pass_20_20) < 1e-9)
wr(sd1e, "Supplementary_Data_1e_HCC_iC1_ReferenceSensitivity.csv")
print(sd1e[, .(pool, rule = substr(reference_rule, 1, 40), K_groups, n_meeting_both_criteria, n_meeting_using_same_study_reference, k6_exact_prob)])

## HBs-HepR iC1 rank by matched gain: every bootstrap resample of its three tumours and three matched livers
## (27 x 27 = 729), with the other 24 groups held fixed
hb_t <- hcc[cohort == "GSE130668" & model == "HBs-HepR", iC1]
hb_l <- livers[cohort == "GSE130668" & liver_group == "HBsAg-positive, 12 months", iC1]
hb_o <- g25[subtype == "iC1" & model != "HBs-HepR", tumour_minus_matched]
stopifnot(length(hb_t) == 3L, length(hb_l) == 3L, length(hb_o) == 24L)
draw3 <- as.matrix(expand.grid(1:3, 1:3, 1:3))
med3 <- function(v) apply(draw3, 1L, function(i) median(v[i]))
hb_rank <- 1L + rowSums(outer(as.vector(outer(med3(hb_t), med3(hb_l), "-")), hb_o, function(a, b) b > a + EPS))
hb_tab <- table(hb_rank) / length(hb_rank)
stopifnot(length(hb_rank) == 729L)
cat("HBs-HepR rank by matched gain:", paste(sprintf("%s: %.1f%%", names(hb_tab), 100 * hb_tab), collapse = ", "), "\n")

## Patient cut-offs (post hoc). The patient median and Q25 come from small held-out groups: 17 to 20 patients for each
## HCC subtype. Each check changes only the patients. The panels, mouse groups and liver references stay fixed.
##   Leave-one-out  leave out each held-out patient in turn and recalculate the cut-off
##   Bootstrap      resample the held-out patients with replacement (100,000 draws; percentile interval, quantile type 1)
##   Matrix         in HCC, repeat with RSEM scores for the same patients (SD1h) instead of STAR counts
stat_of <- function(k) if (k == "Q25") function(z) unname(quantile(z, 0.25)) else median
loo_of  <- function(v, k) { fn <- stat_of(k); vapply(seq_along(v), function(i) fn(v[-i]), numeric(1)) }
boot_of <- function(v, k) { fn <- stat_of(k); set.seed(2026); replicate(100000L, fn(sample(v, length(v), replace = TRUE))) }
ci <- function(x) unname(quantile(x, c(0.025, 0.975), type = 1))
tally_text <- function(x) { z <- table(x); paste(sprintf("%s groups: %d runs", names(z), as.integer(z)), collapse = "; ") }

hp <- rd("Supplementary_Data_1h_HCC_PatientScores_STAR_RSEM.csv")[classifier_split == "Held out"]
sv <- fread(file.path(base_dir, "HCC_human_holdout_scores.csv"))
stopifnot(nrow(hp) == 56L, setequal(hp$star_sample, sv$sample),
          max(abs(as.matrix(hp[match(sv$sample, star_sample), paste0("STAR_", CLS3), with = FALSE]) - as.matrix(sv[, ..CLS3]))) < 1e-5)
cut_sets <- list("All 25 groups with same-study liver" = function(x) x, "19 groups from public studies" = function(x) x[cohort != "This study"],
                 "24 groups, without GSE67790" = function(x) x[cohort != "GSE67790"],
                 "18 groups with a compiled reference" = function(x) x[has_compiled_reference == TRUE])
cutoffs <- rbindlist(lapply(c("STAR", "RSEM"), function(mx) rbindlist(lapply(CLS3, function(s) rbindlist(lapply(if (s == "iC1") c("Q25", "Median") else "Q25", function(k) {
  v <- hp[subtype == s][[paste0(mx, "_", s)]]; cut <- stat_of(k)(v); loo <- loo_of(v, k); bt <- boot_of(v, k); bc <- ci(bt)
  one <- function(d, set, rule) {                     # d has columns: score, gain (over liver) and label
    meets <- function(z) if (k == "Q25") d$score >= z - EPS else d$gain >= 20 - EPS & d$score - z >= -20 - EPS
    n_at <- function(z) { u <- unique(z); vapply(u, function(q) sum(meets(q)), integer(1))[match(z, u)] }
    nl <- n_at(loo); nb <- ci(n_at(bt)); hit <- meets(cut)
    data.table(subtype = s, measure = if (k == "Q25") "Reach patient Q25" else "Meet both criteria", group_set = set, reference_rule = rule,
               patient_matrix = mx, role = if (mx == "STAR") "Main analysis" else "Sensitivity", n_patients = length(v), patient_cutoff = cut,
               n_groups = nrow(d), n_meeting = sum(hit), loo_cutoff_min = min(loo), loo_cutoff_max = max(loo), loo_n_min = min(nl), loo_n_max = max(nl),
               loo_distribution = tally_text(nl), boot_cutoff_lo = bc[1L], boot_cutoff_hi = bc[2L], boot_n_lo = nb[1L], boot_n_hi = nb[2L],
               groups_meeting = d[hit][order(-score, label), paste(label, collapse = "; ")])
  }
  x <- g25[subtype == s, .(cohort, has_compiled_reference, score = tumour_median, gain = tumour_minus_matched, label = paste(cohort, model))]
  r <- rbindlist(lapply(names(cut_sets), function(n) one(cut_sets[[n]](x), n, if (k == "Q25") "Not used" else "Matched same-study liver")))
  if (k == "Median") for (rule in c("r_matched25", "r_fixed"))
    r <- rbind(r, one(pool1[, .(score, gain = score - get(rule), label = paste(cohort, model))], "All 54 candidate groups",
                      if (rule == "r_fixed") "Fixed pooled reference" else "Matched same-study liver for 25 groups, otherwise fixed"))
  r
}))))))
stopifnot(nrow(cutoffs) == 2L * (3L * 4L + 4L + 2L),
          cutoffs[role == "Main analysis" & measure == "Reach patient Q25" & subtype == "iC2" & startsWith(group_set, "All 25"), n_meeting] ==
            rank_summary[subtype == "iC2" & reference == "matched" & startsWith(group_set, "All 25 groups with"), groups_reaching_patient_q25],
          cutoffs[role == "Main analysis" & measure == "Meet both criteria" & startsWith(group_set, "All 25"), n_meeting] ==
            rank_summary[subtype == "iC1" & reference == "matched" & startsWith(group_set, "All 25 groups with"), meeting_both_criteria])
## Exact check: with 17 patients, the bootstrap Q25 is the fifth smallest value, so its distribution is binomial.
v17 <- sort(hp[subtype == "iC2", STAR_iC2]); cdf <- 1 - pbinom(4L, 17L, seq_len(17L) / 17)
c17 <- cutoffs[subtype == "iC2" & patient_matrix == "STAR" & startsWith(group_set, "All 25")]
stopifnot(length(v17) == 17L, v17[which(cdf >= 0.025)[1L]] == c17$boot_cutoff_lo, v17[which(cdf >= 0.975)[1L]] == c17$boot_cutoff_hi)
wr(cutoffs, "Supplementary_Data_6j_HCC_PatientCutoff_Sensitivity.csv")
print(cutoffs[, .(subtype, measure = substr(measure, 1, 10), set = substr(group_set, 1, 22), patient_matrix, cut = patient_cutoff, n = n_meeting,
                  loo = paste(loo_n_min, loo_n_max, sep = "-"), boot = paste(boot_n_lo, boot_n_hi, sep = "-"))])

## SD1i: the 19 top groups, leaving out one held-out patient at a time
sd1_all <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
saved_of <- function(cc) fread(if (cc %chin% c("LUAD", "PRAD")) file.path(res_v1, paste0(cc, "_human_holdout_scores.csv"))
                               else file.path(base_dir, paste0(cc, "_human_holdout_scores.csv")))
top_loo <- rbindlist(lapply(seq_len(nrow(sd1_all)), function(i) {
  r <- sd1_all[i]; h <- saved_of(r$cancer); v <- h[reference == r$subtype][[r$subtype]]
  m <- loo_of(v, "Median"); q <- loo_of(v, "Q25")
  stopifnot(abs(median(v) - r$human_median) < 0.01, abs(quantile(v, 0.25) - r$human_q25) < 0.01)
  data.table(cancer = r$cancer, subtype = r$subtype, cohort = r$cohort, model = r$model, score = r$score, gain_over_primary_reference = r$primary_specificity,
             held_out_patients = length(v), patient_median = r$human_median, loo_median_min = min(m), loo_median_max = max(m),
             patient_q25 = r$human_q25, loo_q25_min = min(q), loo_q25_max = max(q), meets_both_criteria = r$pass_20_20_primary,
             loo_runs_changing_both_criteria = sum((r$primary_specificity >= 20 - EPS & r$score - m >= -20 - EPS) != r$pass_20_20_primary),
             reaches_patient_q25 = r$reaches_patient_q25, loo_runs_changing_q25 = sum((r$score >= q - EPS) != r$reaches_patient_q25))
}))
stopifnot(nrow(top_loo) == 19L, top_loo[, sum(meets_both_criteria)] == 5L, top_loo[, sum(reaches_patient_q25)] == 7L)
wr(top_loo, "Supplementary_Data_1i_TopGroups_LeaveOnePatientOut.csv")
print(top_loo[loo_runs_changing_both_criteria > 0L | loo_runs_changing_q25 > 0L])

## GSE67790 iC2 difference: every bootstrap resample of its three samples and three livers (27 x 27 = 729)
d67 <- as.vector(outer(med3(hcc[cohort == "GSE67790", iC2]), med3(livers[cohort == "GSE67790", iC2]), "-"))
stopifnot(length(d67) == 729L, abs(median(hcc[cohort == "GSE67790", iC2]) - median(livers[cohort == "GSE67790", iC2]) - 2.5) < EPS)
cat(sprintf("GSE67790 iC2 difference: 95%% interval %.2f to %.2f; %.1f%% above zero, %.1f%% equal to zero\n", ci(d67)[1], ci(d67)[2],
            100 * mean(d67 > EPS), 100 * mean(abs(d67) <= EPS)))

## ---- 2 GSE273806 genotype results -----------------------------------------------------------------
perm <- rd("Supplementary_Data_10b_Pten_PermutationTests.csv")
chk5 <- rd("Supplementary_Data_10c_Pten_SensitivityChecks.csv")
geno <- rd("Supplementary_Data_10g_GSE273806_GenotypeMedians.csv")
cells <- rd("Supplementary_Data_10i_GSE273806_DoseDesign.csv")
pos  <- geno[Ctnnb1 == TRUE]; n_pos <- nrow(pos); n_chk <- sum(chk5$informative); obs <- perm$observed[1]
refit_med <- chk5[family == "Training refit", median(estimate)]
rng <- chk5[informative == TRUE, range(estimate)]

## ---- 3 beta-catenin target correlation ----------------------------------------------------------
grp <- rd("Supplementary_Data_10f_BetaCatenin_GroupScores.csv")      # written by apply_hcc_updates.R
grp[, `:=`(C = grepl("Ctnnb1", model), P = grepl("Pten|PTEN", model), G = cohort == "GSE273806")]
sp <- function(x, label, scope) {
  z <- suppressWarnings(cor.test(x$wnt_rank, x$iC1, method = "spearman", exact = FALSE))
  data.table(stratum = label, scope = scope, n = nrow(x), rho = unname(z$estimate), p = z$p.value, method = "Spearman")
}
sd10 <- rbind(
  sp(grp, "All genetic liver groups", "Pooled"),
  sp(grp[C == FALSE], "No Ctnnb1 activation", "Genotype class"),
  sp(grp[C & P], "Ctnnb1 + Pten", "Genotype class"),
  sp(grp[C & !P], "Ctnnb1, no Pten", "Genotype class"),
  sp(grp[(C)], "All Ctnnb1-positive", "Pooled over Pten"),
  sp(grp[C & G], "GSE273806 Ctnnb1-positive", "Pooled over Pten"),
  sp(grp[C & G & P], "GSE273806 Ctnnb1-positive, Pten-deleted", "Genotype class within one study"),
  sp(grp[C & G & !P], "GSE273806 Ctnnb1-positive, Pten-intact", "Genotype class within one study"))
x <- grp[C & G]; rw <- rank(x$wnt_rank); ri <- rank(x$iC1); pt <- as.numeric(x$P)
pr <- cor(resid(lm(rw ~ pt)), resid(lm(ri ~ pt))); df <- nrow(x) - 3L; tt <- pr * sqrt(df / (1 - pr^2))
sd10 <- rbind(sd10, data.table(stratum = "GSE273806 Ctnnb1-positive, adjusted for Pten", scope = "Adjusted", n = nrow(x),
                               rho = pr, p = 2 * pt(-abs(tt), df), method = "Partial rank correlation"))
stopifnot(sd10$n[1:6] == c(43L, 23L, 7L, 13L, 20L, 16L) + c(1L, 0L, 0L, 1L, 1L, 1L) * split_p53fl, sd10$n[6] == n_pos)
wr(sd10, "Supplementary_Data_10_HCC_Pten_WithinClass.csv")
print(sd10)

## association between the subtype call and study or model label (bias-corrected Cramer's V; ties left out)
cramer <- function(g) {
  x <- hcc[candidate != "Tie"]; tb <- table(x[[g]], x$candidate); n <- sum(tb); r <- nrow(tb); k <- ncol(tb)
  phi <- unname(suppressWarnings(chisq.test(tb, correct = FALSE)$statistic)) / n
  sqrt(max(phi - (r - 1) * (k - 1) / (n - 1), 0) / min(r - 1 - (r - 1)^2 / (n - 1), k - 1 - (k - 1)^2 / (n - 1)))
}
v_call <- c(cohort = cramer("cohort"), model = cramer("model")); n_call <- hcc[candidate != "Tie", .N]
ic3 <- hcc[candidate == "iC3", c(GSE273806 = sum(cohort == "GSE273806"), all = .N)]
cat(sprintf("Cramer's V: study %.3f, model %.3f (%d untied calls); iC3 calls %d of %d from GSE273806\n",
            v_call[["cohort"]], v_call[["model"]], n_call, ic3[["GSE273806"]], ic3[["all"]]))

## ---- 4 PDAC cell of origin ----------------------------------------------------------------------
sd13 <- rd("Supplementary_Data_13_External_Validation_SampleScores.csv")
pd <- sd13[cohort %chin% c("GSE164180", "GSE271004")]
pd[, c("origin", "unit") := tstrsplit(sub("\\)$", "", group_or_model), " (", fixed = TRUE)]
centred <- function(v, n) {
  r <- rank(v); w <- 1 / (length(v) + 1); e <- n * (length(v) + 1) / 2
  list(obs = w * (sum(r[seq_len(n)]) - e), null = w * (combn(r, n, sum) - e))
}
pdac <- rbindlist(lapply(unique(pd$unit), function(u) {
  parts <- lapply(c("GSE164180", "GSE271004"), function(co) {
    ac <- pd[unit == u & cohort == co & origin == "Acinar"]; du <- pd[unit == u & cohort == co & origin == "Ductal"]
    list(co = co, ac = ac, du = du, z = centred(c(ac$score_2, du$score_2), nrow(ac)))
  })
  one <- rbindlist(lapply(parts, function(q) data.table(
    unit = u, cohort = q$co, n_acinar = nrow(q$ac), n_ductal = nrow(q$du),
    classical_acinar = median(q$ac$score_2), classical_ductal = median(q$du$score_2),
    difference = median(q$ac$score_2) - median(q$du$score_2),
    acinar_basal_like_first = sum(q$ac$preferred_call == "Basal-like"),
    ductal_basal_like_first = sum(q$du$preferred_call == "Basal-like"),
    ductal_tied = sum(q$du$preferred_call == "Tie"), labellings = length(q$z$null),
    exact_p = mean(abs(q$z$null) >= abs(q$z$obs) - EPS))))
  nn <- as.vector(outer(parts[[1]]$z$null, parts[[2]]$z$null, "+")); oo <- parts[[1]]$z$obs + parts[[2]]$z$obs
  rbind(one, data.table(unit = u, cohort = "Both, stratified by cohort", n_acinar = sum(one$n_acinar), n_ductal = sum(one$n_ductal),
                        labellings = length(nn), exact_p = mean(abs(nn) >= abs(oo) - EPS)), fill = TRUE)
}))
wr(pdac, "Supplementary_Data_13b_PDAC_CellOfOrigin_Tests.csv")
print(pdac)

## ---- 5 LUAD rank stability with clustered resampling --------------------------------------------
sd0 <- rd("Supplementary_Data_0_Master_Sample_Manifest.csv")
## GSE193895: GEO gives a mouse number for every sample
gm <- local({
  x <- readLines(gzfile(file.path(base_dir, "expansion_6cancer_2026-11-29/mouse/meta_audit/GSE193895_series_matrix.txt.gz")), warn = FALSE)
  val <- function(tag, start = "") { v <- strsplit(gsub('"', "", x[startsWith(x, tag)]), "\t"); v <- lapply(v, `[`, -1L); v[[which(vapply(v, function(k) startsWith(k[1L], start), NA))[1L]]] }
  data.table(sample = paste0("GSE193895_", val("!Sample_description")),
             mouse = sub("^mouse: ", "", val("!Sample_characteristics_ch1", "mouse: ")))
})
## The names used earlier and the GEO mouse numbers must define the same animals.
named <- merge(sd0[cohort == "GSE193895", .(sample)], gm, by = "sample")
named[, from_name := sub("_[AB]_[FM]_run[0-9]+$", "", sample)]
stopifnot(nrow(named) == 35L, uniqueN(named$mouse) == 21L, uniqueN(named$from_name) == 21L, uniqueN(named[, .(mouse, from_name)]) == 21L,
          named[!grepl("_norm_", sample), .N == 29L && uniqueN(mouse) == 15L])
sd0[gm, on = "sample", animal_id := paste0("GSE193895_mouse", i.mouse)]
## GSE84447: no separate animal field, but the sample titles start with an animal number (such as CC0299T1)
sd0[cohort == "GSE84447" & !grepl("normallung", sample), animal_id := sub("^(GSE84447_[A-Z]{2}[0-9]{4}).*$", "\\1", sample)]
sd0[cohort == "GSE293599", animal_id := paste0("GSE293599_", sub("^GSE293599_[A-Z]+_([0-9]+).*$", "\\1", sample))]
sd0[, animal_id_basis := fcase(
  cohort == "GSE193895", "GEO sample field 'mouse'",
  cohort == "GSE84447" & !grepl("normallung", sample), "Inferred from the start of the GEO sample title; not a separate GEO field",
  cohort == "GSE293599", "Inferred from the deposited sample name; not a separate GEO field",
  default = "Not separately reported")]
kp <- sd0[cohort == "GSE84447" & grepl("^Kras;Trp53 \\((TMet|TnonMet)\\)$", model)]
stopifnot(sd0[cohort == "GSE193895", uniqueN(animal_id)] == 21L, !sd0[cohort == "GSE293599", any(grepl("lesion", animal_id))],
          nrow(kp) == 19L, uniqueN(kp$animal_id) == 11L, kp[, .N, by = animal_id][, sum(N == 2L)] == 8L,
          kp[, anyDuplicated(animal_id), by = model][, all(V1 == 0L)])
sd0[, tissue_note := fifelse(cohort == "GSE67790", "GEO describes this sample as liver extract from a DEN-treated mouse; tumour dissection is not reported", NA_character_)]
stopifnot(sd0[!is.na(tissue_note), .N] == 3L)
wr(sd0, "Supplementary_Data_0_Master_Sample_Manifest.csv")

sd1c <- rd("Supplementary_Data_1c_TiedTopModels_And_RankStability.csv")
sd2  <- rd("Supplementary_Data_2_SixCancer_ModelAtlas.csv")
luad <- merge(fread(file.path(res_v1, "LUAD_mouse_sample_scores.csv")),
              sd0[cancer == "LUAD", .(sample, animal_id)], by = "sample")
elig <- unique(sd2[cancer == "LUAD" & samples >= 3L &
                     !grepl("Normal|Metastasis|Hyperplasia", site) & !grepl("EGFR_OFF", model), .(cohort, model, site)])
stopifnot(nrow(elig) == 10L)
luad[, unit := fifelse(cohort %chin% c("GSE193895", "GSE293599", "GSE84447"), animal_id, sample)]
st_names <- c("Prox_Inflam", "Prox_Prolif", "TRU")
## Groups in one block share animals, so each draw of animals supplies the profiles for every group in the block.
## The GSE84447 metastatic and non-metastatic primary tumours share eight animals. A draw that leaves a group
## without profiles is repeated. joint = FALSE resamples each group separately.
rank_stability <- function(joint, B = 100000L) {
  set.seed(20261130)
  elig[, block := if (joint) fifelse(cohort == "GSE84447", "GSE84447", paste(cohort, model)) else paste(cohort, model)]
  out <- vector("list", nrow(elig))
  for (bk in unique(elig$block)) {
    gi <- which(elig$block == bk)
    d <- rbindlist(lapply(gi, function(i) luad[cohort == elig$cohort[i] & model == elig$model[i] & site == elig$site[i]][, g := i]))
    stopifnot(nrow(d) > 0L)
    byu <- split(seq_len(nrow(d)), d$unit); k <- length(byu); m <- as.matrix(d[, ..st_names]); res <- lapply(gi, function(i) matrix(NA_real_, B, 3L))
    for (r in seq_len(B)) repeat {
      i <- unlist(byu[sample.int(k, k, TRUE)], use.names = FALSE); parts <- lapply(gi, function(g0) i[d$g[i] == g0])
      if (all(lengths(parts) > 0L)) { for (q in seq_along(gi)) res[[q]][r, ] <- apply(m[parts[[q]], , drop = FALSE], 2L, median); break }
    }
    out[gi] <- res
  }
  rbindlist(lapply(seq_along(st_names), function(s) {
    m <- sapply(out, function(z) z[, s]); mx <- apply(m, 1L, max); at <- abs(m - mx) < EPS; solo <- rowSums(at) == 1L
    data.table(subtype = st_names[s], elig[, .(cohort, model, site)],
               strict = round(100 * colMeans(at & solo), 1), tied = round(100 * colMeans(at), 1))
  }))
}
clus <- rank_stability(TRUE); sep <- rank_stability(FALSE)
setnames(clus, c("strict", "tied"), c("boot_strict_top1_pct_cluster", "boot_tied_or_top1_pct_cluster"))
clus[sep, on = .(subtype, cohort, model, site), `:=`(boot_strict_top1_pct_groups_separate = i.strict, boot_tied_or_top1_pct_groups_separate = i.tied)]
wr(clus, "Supplementary_Data_1d_LUAD_AnimalCluster_RankStability.csv")
sd1c <- sd1c[, setdiff(names(sd1c), c("boot_strict_top1_pct_cluster", "boot_tied_or_top1_pct_cluster")), with = FALSE]
sd1c <- merge(sd1c, clus[, .(cancer = "LUAD", subtype, cohort, model, boot_strict_top1_pct_cluster, boot_tied_or_top1_pct_cluster)],
              by = c("cancer", "subtype", "cohort", "model"), all.x = TRUE, sort = FALSE)
wr(sd1c, "Supplementary_Data_1c_TiedTopModels_And_RankStability.csv")
print(sd1c[cancer == "LUAD", .(subtype, model, boot_strict_top1_pct, boot_strict_top1_pct_cluster,
                               boot_tied_or_top1_pct, boot_tied_or_top1_pct_cluster)])

## ---- 6 table corrections ------------------------------------------------------------------------
sd1 <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
old <- c("normal_score", "specificity", "in_corner", "pass_20_20", "pass_15_15", "mouse_spec_ci_lo", "mouse_spec_ci_hi")
old <- intersect(old, names(sd1)); if (length(old)) setnames(sd1, old, paste0("pooled_ref_", old))
stopifnot("pooled_ref_normal_score" %chin% names(sd1), "primary_normal_score" %chin% names(sd1))
wr(sd1, "Supplementary_Data_1_SixCancer_TwoAxis.csv")

py <- fread(file.path(base_dir, "BRCA_PyMT_cross_study_sample_scores.csv"))[cohort == "GSE76772"]
stopifnot(nrow(py) == 6L)
sd13 <- sd13[cohort != "GSE76772"]
sd13 <- rbind(sd13, py[, .(figure_or_section = "Supplementary Fig. 1c", cancer = "BRCA", cohort, sample_id = sample,
  title = NA_character_, group_or_model = paste0("MMTV-PyMT (", stage, ")"), published_phenotype = stage,
  pair_or_animal_id = sample, pairs_measured = 120L, score_1_name = "Basal", score_1 = Basal, score_2_name = "Her2",
  score_2 = Her2, score_3_name = "LumA", score_3 = LumA, score_4_name = "LumB", score_4 = LumB,
  preferred_call = candidate)], fill = TRUE)
sd13[, record_type := fifelse(grepl("Spliced-length proxy", group_or_model),
                              "Repeat score of the same profile in another expression unit", "Primary score")]
wr(sd13, "Supplementary_Data_13_External_Validation_SampleScores.csv")
cat(sprintf("SD13: %d rows, %d unique profiles\n", nrow(sd13), uniqueN(sd13$sample_id)))

sd7b <- rd("Supplementary_Data_7b_All_GSE_Registry.csv")[accession != "GSE246914"]
sd7b[accession == "GSE76772", figures_used := "Supplementary Fig. 1c / SD13"]
sd7b[accession %chin% c("GSE164180", "GSE271004"), figures_used := "Fig. 2d; Supplementary Fig. 2d / SD13"]
sd7b[accession %chin% ADDED_LIVER_STUDIES, `:=`(role_normal_reference = TRUE, role_fig6_reference_audit = TRUE,
                                                figures_used = "Figs. 1-4/7 (Core atlas); Fig. 6")]
stopifnot(sd7b[accession %chin% ADDED_LIVER_STUDIES, .N] == 6L)
roles <- grep("^role_", names(sd7b), value = TRUE)
stopifnot(nrow(sd7b) == 46L, all(rowSums(as.matrix(sd7b[, ..roles])) > 0))
wr(sd7b, "Supplementary_Data_7b_All_GSE_Registry.csv")

## one sample-level score table for every core profile, so that all plotted points are in the package
core_ids <- sd0[grepl("^Core", atlas_role), .(cancer, sample, cohort, model, site, model_type, atlas_role)]
long <- function(cc, file, cols) {
  x <- fread(file); x <- merge(core_ids[cancer == cc], x[, c("sample", cols), with = FALSE], by = "sample")
  melt(x, measure.vars = cols, variable.name = "subtype", value.name = "score")
}
sd2b <- rbindlist(list(
  long("HCC",  hcc_input_path("HCC_mouse_sample_scores.csv"),  c("iC1", "iC2", "iC3")),
  long("CRC",  file.path(base_dir, "CRC_mouse_sample_scores.csv"),  paste0("CMS", 1:4)),
  long("BRCA", file.path(base_dir, "BRCA_mouse_sample_scores.csv"), c("Basal", "Her2", "LumA", "LumB")),
  long("PAAD", file.path(base_dir, "PAAD_mouse_sample_scores.csv"), c("Basal-like", "Classical")),
  long("LUAD", file.path(res_v1, "LUAD_mouse_sample_scores.csv"),   c("TRU", "Prox_Prolif", "Prox_Inflam")),
  long("PRAD", file.path(res_v1, "PRAD_mouse_sample_scores.csv"),   c("mRNA1", "mRNA2", "mRNA3"))))
stopifnot(uniqueN(sd2b, by = c("cancer", "sample")) == n_core, !anyNA(sd2b$score))
wr(sd2b, "Supplementary_Data_2b_Core_SampleScores.csv")
wr(fread(file.path(res_v1, "PRAD_human_normal_scores.csv")), "Supplementary_Data_2c_HumanNormalProstate_Scores.csv")

## Fig. 6 comparison table: fill in medians and sample numbers, and mark or remove rows that are no longer plotted
sd6d <- rd("Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv")
sd6d[panel == "Fig6a_cohort_iC2", panel := "Not plotted: cohort-level iC2"]
sd6d <- sd6d[!panel %chin% c("Fig6c_repeated_models", "Not plotted: repeated model labels")]      # SD6i now covers every study
ihcc <- file.path(base_dir, "manuscript/genome_medicine/Integrated_HCC/data")
ref6 <- rbind(
  fread(file.path(ihcc, "alb_contrasts.csv"))[, .(panel = "Fig6e_AlbCreMyc", cohort, subtype, nt = n_Tumour, nc = n_Reference, tm = median_Tumour, cm = median_Reference, d = difference)],
  fread(file.path(ihcc, "den_contrasts.csv"))[, .(panel = "Fig6f_DEN_ref", cohort, subtype, nt = `n_DEN-exposed`, nc = n_Reference, tm = `median_DEN-exposed`, cm = median_Reference, d = difference)])
sd6d[, `:=`(n_tumour = as.integer(n_tumour), n_control = as.integer(n_control), tumour = as.numeric(tumour), control = as.numeric(control))]
sd6d[ref6, on = .(panel, cohort, subtype), `:=`(n_tumour = i.nt, n_control = i.nc, tumour = i.tm, control = i.cm, chk = i.d)]
stopifnot(sd6d[!is.na(chk), .N] == 12L, sd6d[!is.na(chk), max(abs(chk - estimate))] < 1e-4)
sd6d[, chk := NULL]
wr(sd6d, "Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv")

## annotation table: replace the Fig. 5-6 rows and add the new ones
sd12 <- rd("Supplementary_Data_12_Figure_Annotations.csv")
sd12 <- sd12[!figure %chin% c("Fig4a", "Fig5a", "Fig5b", "Fig5d", "Fig6a", "Fig6b", "Fig6c", "SuppFig2d", "Results", "Methods", "Fig3b")]
sd12[figure == "Fig3c", figure := "SuppFig5"]
add <- function(fig, key, test, n, effect, extra, p, scope)
  data.table(figure = fig, stat_key = key, test = test, n = n, effect = effect, ci_or_extra = extra,
             nominal_p = p, adj_scope = scope, adj_q = NA_real_)
cmp <- function(st, set, ref = "matched") { r <- rank_summary[subtype == st & reference == ref & startsWith(group_set, set)]; stopifnot(nrow(r) == 1L); r }
bea <- function(r) sprintf("%d/%d/%d", r$below_reference, r$equal_reference, r$above_reference)
same <- cells[Ctnnb1 == TRUE & MYC == FALSE]; conf <- cells[Ctnnb1 == TRUE & MYC == TRUE]
gap <- function(x) x[Pten == TRUE, mean_of_genotype_median_iC1] - x[Pten == FALSE, mean_of_genotype_median_iC1]
size <- function(x) x[order(-Pten), paste(sprintf("%d %s (%d tumours), %s dose", genotypes, fifelse(genotypes == 1L, "genotype", "genotypes"), tumours, tolower(aav_cre_dose)), collapse = " versus ")]
new12 <- rbindlist(list(
  add("Fig5a", "myc_positive_dose_confounded", "Pten-deleted minus Pten-intact, MYC-positive (dose and Pten inseparable)", conf[, sum(genotypes)],
      round(gap(conf), 2), size(conf), NA_real_, "Descriptive"),
  add("Fig5a", "myc_negative_same_dose", "Pten-deleted minus Pten-intact, MYC-negative (same dose)", same[, sum(genotypes)],
      round(gap(same), 2), paste0(size(same), sprintf("; smallest possible exact P=%.2f", 1 / choose(same[, sum(genotypes)], same[Pten == TRUE, genotypes]))),
      NA_real_, "Descriptive"),
  add("Fig5b", "pten_sensitivity", "Informative sensitivity checks of the MYC-adjusted Pten estimate (dose not separated)", n_chk, round(obs, 2),
      sprintf("min=%.1f|max=%.1f|refit_median=%.1f", rng[1], rng[2], refit_med), NA_real_, "Descriptive"),
  add("Results", "pten_myc_stratified", paste0(perm$test[1], "; dose not exchangeable"), n_pos, round(perm$observed[1], 2),
      sprintf("labellings=%d|as_extreme=%d", perm$labellings[1], perm$n_as_extreme[1]), perm$p_two_sided[1], "Exact, descriptive"),
  add("Results", "interaction_ctnnb1_myc_stratified", paste0(perm$test[4], "; dose not exchangeable"), nrow(geno), round(perm$observed[4], 2),
      sprintf("labellings=%d|as_extreme=%d", perm$labellings[4], perm$n_as_extreme[4]), perm$p_two_sided[4], "Exact, descriptive"),
  add("Results", "interaction_unrestricted", perm$test[6], nrow(geno), round(perm$observed[6], 2), "draws=20000",
      perm$p_two_sided[6], "Monte Carlo")))
key <- c("all", "no_ctnnb1", "ctnnb1_pten", "ctnnb1_no_pten", "all_ctnnb1", "gse273806_ctnnb1",
         "gse273806_pten_deleted", "gse273806_pten_intact", "gse273806_adjusted_pten")
new12 <- rbind(new12, sd10[, add("Fig5d", paste0("wnt_vs_iC1_", key), paste(method, stratum, sep = ": "), n, round(rho, 3), scope, p, "Unadjusted")])
new12 <- rbind(new12,
  add("Fig6a", "iC2_reference", "HCC groups below / equal / above matched same-study liver on iC2", 25L, NA_real_,
      sprintf("matched=%s|q25=%s|reach_q25=%d|within_one_gene_pair=%d|without_GSE67790=%s|without_GSE67790_reach_q25=%d|high_dose_GSE276089=%s|compiled18=%s|matched18=%s|reach_q25_18=%d",
              bea(cmp("iC2", "All 25 groups with")), unique(g25[subtype == "iC2", human_q25]), cmp("iC2", "All 25 groups with")$groups_reaching_patient_q25,
              cmp("iC2", "All 25 groups with")$within_one_gene_pair, bea(cmp("iC2", "24 groups")), cmp("iC2", "24 groups")$groups_reaching_patient_q25,
              bea(cmp("iC2", "All 25 groups, high")), bea(cmp("iC2", "18 groups", "compiled")), bea(cmp("iC2", "18 groups")),
              cmp("iC2", "18 groups")$groups_reaching_patient_q25), NA_real_, "Descriptive"),
  add("Fig6b", "iC1_rank_agreement", "Spearman, tumour score versus gain over matched liver (iC1)", 25L, cmp("iC1", "All 25 groups with")$spearman_score_vs_gain,
      sprintf("discordant=%d/%d|q25=%s|reach_q25=%d|meet_both=%d|compiled18_rho=%.3f|compiled18_discordant=%d/%d|matched18_rho=%.3f",
              cmp("iC1", "All 25 groups with")$discordant_pairs, cmp("iC1", "All 25 groups with")$total_pairs, unique(g25[subtype == "iC1", human_q25]),
              cmp("iC1", "All 25 groups with")$groups_reaching_patient_q25, cmp("iC1", "All 25 groups with")$meeting_both_criteria,
              cmp("iC1", "18 groups", "compiled")$spearman_score_vs_gain, cmp("iC1", "18 groups", "compiled")$discordant_pairs,
              cmp("iC1", "18 groups", "compiled")$total_pairs, cmp("iC1", "18 groups")$spearman_score_vs_gain), NA_real_, "Descriptive"),
  add("SuppFig2d", "pdac_origin_stratified", "Exact rank-sum test stratified by cohort (post hoc)", 16L, NA_real_,
      paste(pdac[unit == "Deposited counts" & cohort != "Both, stratified by cohort", sprintf("%s=%.3f", cohort, exact_p)], collapse = "|"),
      pdac[unit == "Deposited counts" & cohort == "Both, stratified by cohort", exact_p], "Exact"))
## GSE84447 TRU difference with both arms resampled (same draws as run_v7_final_audit.R)
tru <- fread(file.path(res_v1, "LUAD_mouse_sample_scores.csv"))[cohort == "GSE84447"]
tru_t <- tru[model == "Kras;Trp53 (TnonMet)", TRU]; tru_n <- tru[model == "Normal_Lung", TRU]
stopifnot(length(tru_t) == 10L, length(tru_n) == 2L)
set.seed(2026)
two_arm <- quantile(replicate(100000L, median(sample(tru_t, length(tru_t), replace = TRUE)) -
                                         median(sample(tru_n, length(tru_n), replace = TRUE))), c(0.025, 0.975))
new12 <- rbind(new12, add("Fig3b", "luad_tru_two_arm", "GSE84447 TRU tumour minus normal lung, both arms resampled (100,000 draws)",
  length(tru_t) + length(tru_n), median(tru_t) - median(tru_n), sprintf("ci_lo=%.2f|ci_hi=%.2f", two_arm[1], two_arm[2]), NA_real_, "Bootstrap"))
new12 <- rbind(new12, add("Results", "hcc_call_association", "Bias-corrected Cramer's V, subtype call versus study",
  n_call, round(v_call[["cohort"]], 3), sprintf("model_label=%.3f|ic3_calls_GSE273806=%d/%d", v_call[["model"]],
  ic3[["GSE273806"]], ic3[["all"]]), NA_real_, "Descriptive"))
ctn <- rd("Supplementary_Data_3_TCGA_Drivers.csv")[cancer == "HCC" & gene == "CTNNB1"][match(c("iC2", "iC3"), subtype)]
new12 <- rbind(new12, add("Fig4a", "ctnnb1_ic2_vs_ic3", "CTNNB1 mutation in iC2 versus iC3 (two-sided Fisher exact test, post hoc)", ctn[, sum(n_patients)], NA_real_,
  ctn[, paste(sprintf("%s=%d/%d", subtype, n_altered, n_patients), collapse = "|")],
  ctn[, fisher.test(cbind(n_altered, n_patients - n_altered))$p.value], "Unadjusted"))
cq <- function(s, m, set, mx = "STAR", rule = "") {
  x <- cutoffs[subtype == s & startsWith(measure, m) & startsWith(group_set, set) & patient_matrix == mx & (rule == "" | startsWith(reference_rule, rule))]
  stopifnot(nrow(x) == 1L); x
}
s1e <- function(p, r) { x <- sd1e[pool == p & startsWith(reference_rule, r)]; stopifnot(nrow(x) == 1L); x }
pub25 <- cmp("iC2", "19 groups"); pub18 <- cmp("iC2", "12 of those"); pub18c <- cmp("iC2", "12 of those", "compiled")
tn <- clus[subtype == "TRU" & model == "Kras;Trp53 (TnonMet)"]
new12 <- rbind(new12,
  add("Fig6a", "iC2_reference_public", "HCC groups from public studies below / equal / above matched liver on iC2", pub25$n_groups, NA_real_,
      sprintf("studies=%d|matched=%s|reach_q25=%d|within_one_gene_pair=%d|compiled12=%s|matched12=%s|reach_q25_12=%d",
              pub25$n_studies, bea(pub25), pub25$groups_reaching_patient_q25, pub25$within_one_gene_pair, bea(pub18c), bea(pub18),
              pub18$groups_reaching_patient_q25), NA_real_, "Descriptive"),
  add("Fig6b", "hbs_hepr_matched_rank", "HBs-HepR iC1 rank by matched gain among 25 groups, all 729 resamples of its two groups (others fixed)", 6L,
      g25[subtype == "iC1" & model == "HBs-HepR", rank25_matched_gain],
      paste(sprintf("rank%s=%.1f", names(hb_tab), 100 * hb_tab), collapse = "|"), NA_real_, "Exact enumeration"),
  add("Results", "hcc_ic1_pool_references", "Chance that six random HCC groups include one meeting both iC1 criteria (%)", nrow(pool1),
      round(100 * s1e("All candidate groups", "Fixed")$k6_exact_prob, 1),
      sprintf("compiled18=%.1f|matched18=%.1f|matched25=%.1f|same_study_meeting=%d/%d|public_same_study_meeting=%d/%d",
              100 * s1e("All candidate groups", "Compiled")$k6_exact_prob, 100 * s1e("All candidate groups", "Matched same-study reference for the same")$k6_exact_prob,
              100 * s1e("All candidate groups", "Matched same-study reference for all")$k6_exact_prob,
              s1e("Groups with same-study liver", "Matched same-study reference for all")$n_meeting_both_criteria,
              s1e("Groups with same-study liver", "Matched same-study reference for all")$K_groups,
              s1e("Groups from public studies with same-study liver", "Matched same-study reference for all")$n_meeting_both_criteria,
              s1e("Groups from public studies with same-study liver", "Matched same-study reference for all")$K_groups), NA_real_, "Exact"),
  add("Fig6a", "gse67790_resampling", "GSE67790 iC2 difference from matched liver, all 729 resamples of its two groups of three", 6L, 2.5,
      sprintf("ci_lo=%.2f|ci_hi=%.2f|above_zero=%.1f|equal_zero=%.1f", ci(d67)[1], ci(d67)[2], 100 * mean(d67 > EPS), 100 * mean(abs(d67) <= EPS)),
      NA_real_, "Exact enumeration"),
  add("Fig6a", "iC2_q25_leave_one_patient_out", "HCC groups reaching patient Q25 for iC2 (of 25), leaving out one of 17 patients or resampling them",
      25L, cq("iC2", "Reach", "All 25")$n_meeting,
      with(cq("iC2", "Reach", "All 25"), sprintf("loo=%d-%d|runs=%s|public_loo=%d-%d|bootstrap_q25=%.1f-%.1f|bootstrap_groups=%d-%d", loo_n_min, loo_n_max,
           loo_distribution, cq("iC2", "Reach", "19")$loo_n_min, cq("iC2", "Reach", "19")$loo_n_max, boot_cutoff_lo, boot_cutoff_hi, boot_n_lo, boot_n_hi)),
      NA_real_, "Post hoc"),
  add("Fig6b", "iC1_both_criteria_leave_one_patient_out", "HCC groups meeting both iC1 criteria (of 25), leaving out one of 20 patients or resampling them",
      25L, cq("iC1", "Meet", "All 25")$n_meeting,
      with(cq("iC1", "Meet", "All 25"), sprintf("loo=%d-%d|bootstrap_median=%.2f-%.2f|bootstrap_groups=%d-%d", loo_n_min, loo_n_max, boot_cutoff_lo, boot_cutoff_hi, boot_n_lo, boot_n_hi)),
      NA_real_, "Post hoc"),
  add("Results", "hcc_rsem_patient_cutoffs", "HCC results when the same held-out patients are scored with RSEM instead of STAR counts", 56L, NA_real_,
      sprintf("iC1_median=%s|both_25=%d|both_54=%d|k6_prob=%.1f|iC2_q25=%s|iC2_reach=%d|iC3_q25=%s|iC3_reach=%d|added=%s",
              cq("iC1", "Meet", "All 25", "RSEM")$patient_cutoff, cq("iC1", "Meet", "All 25", "RSEM")$n_meeting,
              cq("iC1", "Meet", "All 54", "RSEM", "Matched")$n_meeting, 100 * p6(cq("iC1", "Meet", "All 54", "RSEM", "Matched")$n_meeting, 54L),
              cq("iC2", "Reach", "All 25", "RSEM")$patient_cutoff, cq("iC2", "Reach", "All 25", "RSEM")$n_meeting,
              cq("iC3", "Reach", "All 25", "RSEM")$patient_cutoff, cq("iC3", "Reach", "All 25", "RSEM")$n_meeting,
              paste(setdiff(strsplit(cq("iC1", "Meet", "All 25", "RSEM")$groups_meeting, "; ")[[1L]],
                            strsplit(cq("iC1", "Meet", "All 25")$groups_meeting, "; ")[[1L]]), collapse = ", ")), NA_real_, "Sensitivity"),
  add("Methods", "pooled_liver_reference_with_added_livers", "Median of the pooled mouse liver reference, before and after adding 16 unpaired livers", 93L, NA_real_,
      paste(sprintf("%s=%s/%s", CLS3, format(unlist(pooled[1L, ..CLS3]), trim = TRUE), format(unlist(pooled[2L, ..CLS3]), trim = TRUE)), collapse = "|"),
      NA_real_, "Descriptive"),
  add("Results", "luad_tru_rank_resampling", "GSE84447 non-metastatic group ranked first on TRU, animals resampled jointly (%)", 10L, tn$boot_strict_top1_pct_cluster,
      sprintf("first_or_tied=%.1f|separate_first=%.1f|separate_first_or_tied=%.1f", tn$boot_tied_or_top1_pct_cluster,
              tn$boot_strict_top1_pct_groups_separate, tn$boot_tied_or_top1_pct_groups_separate), NA_real_, "Bootstrap"))

## Fig. 7: Benjamini-Hochberg adjustment across the five biological programmes, and the proliferation correlation
## after removing differences between cancers (permuting subtype pairs within each cancer). "Length-normalised" means
## that patient and mouse data are both normalised (run_expression_programmes.R).
tme <- rd("Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv")
bio <- c("CD8_Cytotoxic", "IFNg_AntigenPres", "Macrophage_Myeloid", "CAF_TGFb_Stroma", "CellCycle_Prolif")
wil <- tme[tme_program %chin% bio, .(d = median(delta_tpm)), by = .(tme_program, cancer)][
  , .(p = wilcox.test(d, exact = TRUE)$p.value, med6 = median(d), lo = min(d), hi = max(d), lower = sum(d < 0)), by = tme_program]
stopifnot(nrow(wil) == 5L)
wil[, q := p.adjust(p, "BH")]
caf <- wil[tme_program == "CAF_TGFb_Stroma"]
perms <- function(v) if (length(v) < 2L) list(v) else do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(w) c(v[i], w))))
within_rank <- function(prog, hcol, mcol) {
  d <- tme[tme_program == prog]; h <- rank(d[[hcol]]); m <- rank(d[[mcol]])
  h <- h - ave(h, d$cancer); m <- m - ave(m, d$cancer); tot <- 0
  for (b in split(seq_len(nrow(d)), d$cancer)) tot <- as.vector(outer(tot, vapply(perms(b), function(q) sum(h[b] * m[q]), numeric(1)), "+"))
  o <- sum(h * m); list(r = o / sqrt(sum(h^2) * sum(m^2)), N = length(tot), k = sum(abs(tot) >= abs(o) - 1e-7), n = nrow(d))
}
sd12 <- sd12[!stat_key %chin% c("caf_bh_five_programmes", "proliferation_within_cancer", "proliferation_no_overlap_within_cancer", "tme_unit_versions",
                                "patient_cutoff_top_groups", "cms3_training_and_other_patients")]
new12 <- rbind(new12, add("Fig7a", "caf_bh_five_programmes", "CAF programme: exact Wilcoxon on six cancer medians, length-normalised in both species", 6L, round(caf$med6, 2),
  sprintf("cancers_lower=%d/6|range=%.1f to %.1f", caf$lower, caf$lo, caf$hi), caf$p, "BH across five biological programmes"))
new12[stat_key == "caf_bh_five_programmes", adj_q := round(caf$q, 4)]
for (z in list(c("CellCycle_Prolif", "proliferation_within_cancer"), c("CellCycle_NoOverlap", "proliferation_no_overlap_within_cancer"))) {
  w <- within_rank(z[1L], "human_score", "mouse_score"); w2 <- within_rank(z[1L], "human_score_tpm", "mouse_score_tpm")
  new12 <- rbind(new12, add("Fig7b", z[2L], paste0(z[1L], ": rank correlation within cancers (exact permutation within cancers)"), w$n, round(w$r, 3),
    sprintf("as_extreme=%d/%d|length_normalised_r=%.3f|length_normalised_p=%.4f", w$k, w$N, w2$r, w2$k / w2$N), w$k / w$N, "Exact, post hoc"))
}
s4c <- rd("Supplementary_Data_4c_TME_Sensitivity_Stats.csv"); s4e <- rd("Supplementary_Data_4e_TME_UnitSensitivity.csv")
p4 <- function(k) { x <- s4c[tme_program == k]; stopifnot(nrow(x) == 1L); x }
short <- c(CD8_Cytotoxic = "CD8", IFNg_AntigenPres = "IFNg", CAF_TGFb_Stroma = "CAF")
i <- sd12[, which(stat_key == "tme_len_norm_summary")]; j <- sd12[, which(stat_key == "cd8_gap")]
stopifnot(length(i) == 1L, length(j) == 1L)
sd12[i, `:=`(test = "Cancer-level exact Wilcoxon (n=6) after length normalisation of both species (all 19 pairs, and 18 without the sorted group)",
             ci_or_extra = paste(vapply(names(short), function(k) sprintf("%s=%d/6(p=%.4f;noFACS=%.2f)", short[[k]], p4(k)$cancers_neg_tpm,
                                                                           p4(k)$cancer6_wilcox_p_tpm, p4(k)$median_delta_tpm_noFACS), ""), collapse = ";"),
             nominal_p = p4("CAF_TGFb_Stroma")$cancer6_wilcox_p_tpm)]
sd12[j, `:=`(test = "CD8_Cytotoxic (7/12) median bulk gap, original versus length-normalised in both species",
             ci_or_extra = sprintf("len_norm=%.2f", p4("CD8_Cytotoxic")$median_delta_tpm), nominal_p = p4("CD8_Cytotoxic")$lme_p_tpm)]
new12 <- rbind(new12, add("Fig7a", "tme_unit_versions", "Cancers (of 6) with lower mouse scores in each of five versions (SD4e order), and cancers that were ever not lower", 5L, NA_real_,
  paste(c(vapply(names(short), function(k) sprintf("%s=%s", short[[k]], s4e[tme_program == k, paste(cancers_lower, collapse = ",")]), ""),
          paste0("not_lower=", paste(names(which(vapply(c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD"), function(cc)
            any(s4e[tme_program %chin% names(short)][[paste0("gap_", cc)]] >= 0), NA))), collapse = ","))), collapse = "|"), NA_real_, "Sensitivity"))
## Fig. 1: which top-group results depend on a single held-out patient, and CMS3 in training and other patients
chg <- top_loo[loo_runs_changing_both_criteria > 0L | loo_runs_changing_q25 > 0L]
new12 <- rbind(new12, add("Fig1a,b", "patient_cutoff_top_groups", "Top groups whose result changes when one held-out patient is left out", 19L, nrow(chg),
  paste(c(sprintf("both_criteria=%d/19|q25=%d/19", top_loo[, sum(meets_both_criteria)], top_loo[, sum(reaches_patient_q25)]),
          chg[, sprintf("%s %s: both %d, q25 %d of %d runs", cancer, subtype, loo_runs_changing_both_criteria, loo_runs_changing_q25, held_out_patients)]),
        collapse = "|"), NA_real_, "Post hoc"))
f3 <- rd("Supplementary_Data_1f_HumanDifference_PatientSets.csv")[cancer == "CRC" & subtype == "CMS3"]
g3 <- function(s) { x <- f3[patient_set == s]; stopifnot(nrow(x) == 1L); sprintf("%.2f (n=%d)", x$difference, x$n_tumour) }
new12 <- rbind(new12, add("Fig1c", "cms3_training_and_other_patients", "CRC CMS3 tumour minus normal, by label source and patients", 359L, NA_real_,
  paste(sprintf("%s=%s", c("same_62_published", "same_62_cmscaller", "cmscaller_without_training", "all_cmscaller"),
                c(g3("62 patients with both labels: published labels"), g3("62 patients with both labels: CMScaller calls"),
                  g3("CMScaller calls, without the 63 training patients"), g3("All CMScaller calls"))), collapse = "|"), NA_real_, "Descriptive"))
## Fig. 1c: patient differences from run_human_calibration.R, and the same results with other patient sets
h1 <- sd1[, .(cancer, subtype, human_delta_TN, primary_specificity)]
hset <- rd("Supplementary_Data_1f_HumanDifference_PatientSets.csv")
swap <- function(...) {                               # replace the main patient set with another one, for one or more cancers
  z <- copy(h1)
  for (s in list(...)) { u <- hset[patient_set == s[2L] & cancer == s[1L]]; stopifnot(nrow(u) > 0L); z[u, on = .(cancer, subtype), human_delta_TN := i.difference] }
  z[, sprintf("%d, rho %.3f", sum(human_delta_TN < 20 - EPS), cor(human_delta_TN, primary_specificity, method = "spearman"))]
}
held5 <- lapply(c("HCC", "BRCA", "PAAD", "LUAD", "PRAD"), function(k) c(k, "Held-out patients only"))
fig1c <- suppressWarnings(h1[, cor.test(human_delta_TN, primary_specificity, method = "spearman")])
i <- sd12[, which(figure == "Fig1c" & stat_key == "human_vs_mouse_dTN")]; stopifnot(length(i) == 1L, nrow(h1) == 19L)
sd12[i, `:=`(effect = round(unname(fig1c$estimate), 4), nominal_p = signif(fig1c$p.value, 3),
             ci_or_extra = sub("n_human_lt20=[0-9]+", sprintf("n_human_lt20=%d", sum(!sd1$human_passes_20)), ci_or_extra))]
new12 <- rbind(new12, add("Fig1c", "human_difference_patient_sets", "Subtypes below +20 in patients, and Spearman correlation with the mouse difference, by patient set", 19L,
  round(unname(fig1c$estimate), 3), paste(c(
    paste0("main=", swap()), paste0("PAAD 76 high-purity=", swap(c("PAAD", "76 high-purity tumours, all histologies"))),
    paste0("PAAD 69 high-purity ductal=", swap(c("PAAD", "69 high-purity ductal adenocarcinomas"))),
    paste0("CRC published labels=", swap(c("CRC", "Published labels (63 training patients)"))),
    paste0("PAAD 76 high-purity and CRC published labels=", swap(c("PAAD", "76 high-purity tumours, all histologies"),
                                                                  c("CRC", "Published labels (63 training patients)"))),
    paste0("HCC RSEM matrix=", swap(c("HCC", "All labelled patients, RSEM matrix"))),
    paste0("held-out patients (CRC GSE39582)=", do.call(swap, c(held5, list(c("CRC", "GSE39582 held-out patients and non-tumour mucosa")))))), collapse = "|"),
  NA_real_, "Descriptive"))
sd12 <- sd12[stat_key != "human_difference_patient_sets"]
sd12 <- rbind(sd12, new12)
print(new12[stat_key == "human_difference_patient_sets", ci_or_extra])
wr(sd12, "Supplementary_Data_12_Figure_Annotations.csv")
cat(sprintf("\nSD12 rows: %d. All revision analyses finished.\n", nrow(sd12)))
