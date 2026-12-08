#!/usr/bin/env Rscript
## Patient tumour-minus-normal differences (Fig. 1c), and which patients each analysis used.
## Run after apply_hcc_updates.R, and before run_human_driver_frequencies.R and run_v8_review_revision.R.
## Writes only to the supplementary tables:
##   SD1   updates the human columns
##   SD1f  the same differences in every patient set (main analysis and sensitivity analyses)
##   SD1g  one row per patient for PAAD and CRC, with each label and how the patient was used.
##         run_human_driver_frequencies.R adds mutation_data and in_driver_frequencies, so always run it afterwards.
##   SD1h  HCC scores from both expression matrices, for each labelled patient and normal liver
##   SD11  updates the human columns of the three TCGA iCluster rows
##
## Every score uses the locked panels. No panel is retrained.
##
## Expression matrices: patients and normal tissue must be scored in the matrix used by the classifier, because
## the patient median and Q25 come from the classifier's held-out scores. The script stops if the matrix used here
## does not reproduce those scores.
##   HCC               TCGA STAR counts. Earlier versions used RSEM here, but the classifier used STAR. RSEM is now a
##                     sensitivity analysis.
##   BRCA, PAAD, LUAD  TCGA RNASeqV2 RSEM. It reproduces the saved scores. The files are in the TCGAplot folder, but
##                     they hold log2(RSEM + 0.1), scaled so that each upper quartile is about 1,000. They are not TPM.
##   PRAD              As above, but OCLN is missing. This drops one pair and changes a score by at most 2.5 points.
##   CRC               The held-out patients are from GSE39582 (array), so they cannot be compared in this way. The
##                     TCGA tumours and normal tissue both use RSEM.
## Neither STAR counts nor RSEM are normalised for gene length.
## Patients in the main analysis:
##   HCC, BRCA, LUAD, PRAD  all patients with a published subtype label. The classifiers used the same patients.
##   PAAD                   the 142 ductal adenocarcinomas used by the classifier. Earlier versions used 76
##                          high-purity tumours. Seven of them are not ductal adenocarcinomas. Three of the seven
##                          are adenosquamous, and all three are Basal-like.
##   CRC                    359 tumours with a CMScaller call (FDR < 0.05). Published labels were available here for
##                          only 63 TCGA tumours, and all 63 were used to train the classifier.
## A difference below +20 is a property of the score. It does not show that a subtype is differentiated, so
## described_as_differentiated is a separate column.
## Environment variable: PANCANCER_SD_DIR (folder of tables to update).
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
sd_dir   <- Sys.getenv("PANCANCER_SD_DIR", file.path(nc_dir, "supplementary_data"))
code_dir <- file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark")
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
human    <- file.path(exp_dir, "human")
pilot    <- file.path(base_dir, "../pancancer_mouse_subtype_pilot_2026-11-24")
tcga_dir <- file.path(project, "../Project_o/drug/PSPH/TCGAplot-main/data2/expdata")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
geo_crc  <- file.path(project, "../Project_o/DMY/AKR1C4/sorce code")
source(file.path(base_dir, "fit_gene_order.R"))
source(file.path(base_dir, "gene_order_scores.R"))
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
rd <- function(f) fread(file.path(sd_dir, f))
wr <- function(x, f) {                                # the same rounding as run_v8_review_revision.R
  x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]
  for (k in num) set(x, j = k, value = { v <- x[[k]]; s <- abs(v) >= 1e-3 | v == 0 | is.na(v); w <- signif(v, 6); w[s] <- round(v[s], 6); w[!is.na(v) & abs(v) < 1e-9] <- 0; w })
  fwrite(x, file.path(sd_dir, f))
}
pat <- function(x) substr(x, 1L, 12L)
EPS <- 1e-9
CANCERS <- c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")
## The five subtypes the manuscript describes as differentiated. This is an interpretation, not a score.
DIFFERENTIATED <- data.table(cancer = c("HCC", "CRC", "BRCA", "LUAD", "PRAD"), subtype = c("iC2", "CMS3", "LumA", "TRU", "mRNA3"))

panel_of <- function(cc) fread(file.path(code_dir, "locked_panels", paste0(cc, "_learned_gene_pairs.csv")))
classes_of <- function(p) sort(unique(c(p$class_a, p$class_b)))
held_out <- function(cc) {
  f <- if (cc %chin% c("LUAD", "PRAD")) file.path(exp_dir, "results", paste0(cc, "_human_holdout_scores.csv"))
       else file.path(base_dir, paste0(cc, "_human_holdout_scores.csv"))
  fread(f)
}

## ---- 1 labels ---------------------------------------------------------------------------------------------
lab4 <- fread(file.path(human, "tcga_4cancer_subtypes.csv"))
labels <- list(
  HCC  = lab4[cancer == "HCC", .(patient = pat12, subtype)],
  BRCA = lab4[cancer == "BRCA" & subtype != "Normal", .(patient = pat12, subtype)],
  LUAD = fread(file.path(human, "tcga_luad_published_subtypes.csv"))[
    , .(patient = pat(patient), subtype = c(TRU = "TRU", `prox.-inflam` = "Prox_Inflam", `prox.-prolif.` = "Prox_Prolif")[expression_subtype])][!is.na(subtype)],
  PRAD = fread(file.path(human, "tcga_prad_published_subtypes.csv"))[mRNA_cluster %in% 1:3, .(patient = pat(patient), subtype = paste0("mRNA", mRNA_cluster))])

## PAAD: both published Moffitt labels, histology and purity for all 150 patients
moffitt <- c(`1` = "Basal-like", `2` = "Classical")
paad <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "PAAD")))[
  , .(cancer = "PAAD", patient, histology = `Histological type by RHH`, purity_class = as.character(`Purity Class (high or low)`),
      label_all_samples = unname(moffitt[as.character(get("mRNA Moffitt clusters (All 150 Samples) 1basal  2classical"))]),
      label_high_purity = unname(moffitt[as.character(get("mRNA Moffitt clusters (76 High Purity Samples Only)  1basal  2classical"))]))]
hp_file <- lab4[cancer == "PAAD" & subtype != "LowPurity", .(patient = pat12, file_label = unname(moffitt[subtype]))]
paad[hp_file, on = "patient", file_label := i.file_label]
stopifnot(nrow(paad) == 150L, !anyDuplicated(paad$patient), !anyNA(paad$label_all_samples),
          paad[, identical(label_high_purity, file_label)],                                     # the label file holds the high-purity labels
          paad[!is.na(label_high_purity), all(label_high_purity == label_all_samples)])         # and the two labels never disagree
paad[, file_label := NULL]
paad[, `:=`(ductal = histology == "Ductal adenocarcinoma", high_purity = !is.na(label_high_purity))]
split <- held_out("PAAD")
paad[, classifier_split := fcase(!ductal, "Not used", patient %chin% pat(split$sample), "Held out", default = "Training")]
stopifnot(paad[(ductal), .N] == 142L, paad[(high_purity), .N] == 76L, paad[ductal & high_purity, .N] == 69L,
          paad[classifier_split == "Held out", .N] == 43L, nrow(split) == 43L,
          all(split$reference == paad$label_all_samples[match(pat(split$sample), paad$patient)]))
labels$PAAD <- paad[(ductal), .(patient, subtype = label_all_samples)]

## CRC: CMScaller calls for the TCGA tumours (the same call and seed as run_v3_comprehensive_revision.R), and
## the published labels that CMScaller provides for the TCGA training tumours
coad <- readRDS(file.path(tcga_dir, "COAD_expr_matrix.rds")); read <- readRDS(file.path(tcga_dir, "READ_expr_matrix.rds"))
sh <- intersect(rownames(coad), rownames(read)); crc_m <- cbind(coad[sh, , drop = FALSE], read[sh, , drop = FALSE])
tum <- colnames(crc_m)[substr(colnames(crc_m), 14L, 15L) == "01"]; tum <- tum[!duplicated(pat(tum))]
set.seed(2026)
cms <- suppressMessages(CMScaller::CMScaller(crc_m[, tum, drop = FALSE], RNAseq = !(max(crc_m[, tum], na.rm = TRUE) < 50),
                                             rowNames = "symbol", doPlot = FALSE, verbose = FALSE))
screened <- data.table(patient = pat(rownames(cms)), label_cmscaller = as.character(cms$prediction), cmscaller_fdr = cms$FDR)
screened[!(label_cmscaller %chin% paste0("CMS", 1:4) & !is.na(cmscaller_fdr) & cmscaller_fdr < 0.05), label_cmscaller := NA_character_]
caller <- screened[!is.na(label_cmscaller)]
data(crcTCGAsubset, package = "CMScaller", envir = environment())
pub <- as.data.table(Biobase::pData(crcTCGAsubset), keep.rownames = "sample")[
  as.character(CMS.Syn) %chin% paste0("CMS", 1:4), .(patient = pat(sample), label_published = as.character(CMS.Syn))]
stopifnot(length(tum) == 380L, nrow(screened) == 380L, nrow(caller) == 359L, nrow(pub) == 63L, !anyDuplicated(pub$patient),
          all(pub$patient %chin% screened$patient))
crc <- merge(screened, pub, by = "patient", all = TRUE)                                         # all 380 screened tumours
crc[, `:=`(cancer = "CRC", classifier_split = fifelse(!is.na(label_published), "Training", "Not used"),
           label_status = fcase(!is.na(label_cmscaller) & !is.na(label_published), "CMScaller and published labels",
                                !is.na(label_cmscaller), "CMScaller label only", !is.na(label_published), "Published label only",
                                default = "No label (no CMScaller call with FDR < 0.05)"))]
stopifnot(nrow(crc) == 380L, crc[, sum(label_status == "No label (no CMScaller call with FDR < 0.05)")] == 20L)
labels$CRC <- caller[, .(patient, subtype = label_cmscaller)]
both <- crc[!is.na(label_cmscaller) & !is.na(label_published)]
cat(sprintf("CRC: %d of the 63 published TCGA tumours have a CMScaller call; %d agree (%.0f%%)\n",
            nrow(both), both[, sum(label_cmscaller == label_published)], 100 * both[, mean(label_cmscaller == label_published)]))

## ---- 2 scores and differences --------------------------------------------------------------------------------
read_rsem <- function(cc) readRDS(file.path(tcga_dir, paste0(if (cc == "HCC") "LIHC" else cc, "_expr_matrix.rds")))
read_tcga <- function(cc) if (cc == "CRC") crc_m else if (cc == "HCC") read_lihc_star(project, map_file) else read_rsem(cc)
STAR <- "TCGA STAR counts"; RSEM <- "TCGA RNASeqV2 RSEM"; ARRAY <- "GSE39582 microarray"
summarise_set <- function(d, normal, scores, cls, cc, set, role, source, training, pairs, matrix_used) rbindlist(lapply(cls, function(st) {
  t <- scores[d[subtype == st, sample], st]; n <- normal[, st]; stopifnot(length(t) > 0L, !anyNA(t))
  diff <- median(t) - median(n)
  loo <- vapply(seq_along(n), function(i) median(t) - median(n[-i]), numeric(1))
  data.table(cancer = cc, subtype = st, patient_set = set, role, label_source = source, training_patients = training,
             expression_matrix = matrix_used, pairs_used = pairs,
             n_tumour = length(t), n_normal = length(n), tumour_median = median(t), normal_median = median(n), difference = diff,
             below_20 = diff < 20 - EPS, difference_min_leaving_out_one_normal = min(loo), difference_max_leaving_out_one_normal = max(loo),
             pct_tumours_below_normal_median = 100 * mean(t < median(n)))
}))
SOURCE <- c(HCC = "Published TCGA iClusters", BRCA = "Published TCGA PAM50", LUAD = "Published TCGA expression subtypes",
            PRAD = "Published TCGA mRNA clusters", PAAD = "Published Moffitt clusters (all 150 samples)", CRC = "CMScaller call, FDR < 0.05")
out <- list(); patient_scores <- list()
for (cc in CANCERS) {
  p <- panel_of(cc); cls <- classes_of(p); m <- read_tcga(cc)
  in_panel <- nrow(p); p <- p[gene_a %chin% rownames(m) & gene_b %chin% rownames(m)]
  stopifnot(nrow(p) == in_panel - (cc == "PRAD"))       # OCLN is missing from the PRAD matrix, so one pair cannot be used
  cn <- colnames(m); tc <- cn[substr(cn, 14L, 15L) == "01"]; tc <- sort(tc); tc <- tc[!duplicated(pat(tc))]
  nc <- cn[substr(cn, 14L, 15L) == "11"]
  add_sample <- function(d) { d <- copy(d)[, sample := tc[match(patient, pat(tc))]]; d[!is.na(sample)] }
  d <- add_sample(labels[[cc]])
  ids <- unique(c(d$sample, if (cc == "PAAD") add_sample(paad[, .(patient)])$sample, if (cc == "CRC") add_sample(crc[, .(patient)])$sample))
  v <- votes(rank_expression(m[, c(ids, nc), drop = FALSE]), p, cls)
  nv <- v[nc, , drop = FALSE]
  if (cc != "CRC") {                                  # these scores must match the classifier's saved held-out scores
    s <- held_out(cc); k <- d$sample[match(pat(s$sample), d$patient)]
    gap <- max(abs(v[k, cls] - as.matrix(s[, ..cls])))
    cat(sprintf("%s: %d held-out patients, largest difference from the saved scores %.3g\n", cc, nrow(s), gap))
    stopifnot(!anyNA(k), if (cc == "PRAD") gap <= 2.5 + EPS else gap < 1e-8)                    # PRAD: one pair cannot be used
  }
  add <- function(x, set, role, source, training, normal = nv, scores = v, matrix_used = if (cc == "HCC") STAR else RSEM)
    out[[length(out) + 1L]] <<- summarise_set(x, normal, scores, cls, cc, set, role, source, training, sprintf("%d/%d", nrow(p), in_panel), matrix_used)
  if (cc == "CRC") {
    add(d, "All CMScaller calls", "Main analysis", SOURCE[[cc]], "Some")
    add(d[!patient %chin% pub$patient], "CMScaller calls, without the 63 training patients", "Sensitivity", SOURCE[[cc]], "None")
    add(add_sample(pub[, .(patient, subtype = label_published)]), "Published labels (63 training patients)", "Sensitivity", "Published CMS labels supplied with CMScaller", "All")
    add(add_sample(both[, .(patient, subtype = label_published)]), "62 patients with both labels: published labels", "Sensitivity", "Published CMS labels supplied with CMScaller", "All")
    add(add_sample(both[, .(patient, subtype = label_cmscaller)]), "62 patients with both labels: CMScaller calls", "Sensitivity", SOURCE[[cc]], "All")
  } else {
    hp <- pat(held_out(cc)$sample); stopifnot(all(hp %chin% d$patient))
    add(d, if (cc == "PAAD") "All 142 ductal adenocarcinomas" else "All labelled patients", "Main analysis", SOURCE[[cc]], "Some")
    add(d[patient %chin% hp], "Held-out patients only", "Sensitivity", SOURCE[[cc]], "None")
    add(d[!patient %chin% hp], "Training patients only", "Sensitivity", SOURCE[[cc]], "All")
  }
  if (cc == "HCC") {                                  # the same patients and normal livers in the RSEM matrix
    mr <- read_rsem(cc); cr <- colnames(mr); tr <- sort(cr[substr(cr, 14L, 15L) == "01"]); tr <- tr[!duplicated(pat(tr))]
    nr <- cr[substr(cr, 14L, 15L) == "11"]; dr <- copy(d)[, sample := tr[match(patient, pat(tr))]]
    stopifnot(all(c(p$gene_a, p$gene_b) %chin% rownames(mr)), !anyNA(dr$sample), setequal(pat(nr), pat(nc)), nrow(d) == 183L, length(nc) == 50L)
    vr <- votes(rank_expression(mr[, c(dr$sample, nr), drop = FALSE]), p, cls)
    add(dr, "All labelled patients, RSEM matrix", "Sensitivity", SOURCE[[cc]], "Some", vr[nr, , drop = FALSE], vr, RSEM)
    add(dr[patient %chin% hp], "Held-out patients only, RSEM matrix", "Sensitivity", SOURCE[[cc]], "None", vr[nr, , drop = FALSE], vr, RSEM)
    star_rsem <- function(a, b) setnames(data.table(v[a, cls], vr[b, cls]), c(paste0("STAR_", cls), paste0("RSEM_", cls)))
    hcc_scores <- rbind(
      cbind(d[, .(patient, tissue = "Tumour", subtype, classifier_split = fifelse(patient %chin% hp, "Held out", "Training"), star_sample = sample)],
            rsem_sample = dr$sample, star_rsem(d$sample, dr$sample)),
      cbind(data.table(patient = pat(nc), tissue = "Normal liver", subtype = "", classifier_split = "Not used", star_sample = nc,
                       rsem_sample = nr[match(pat(nc), pat(nr))]), star_rsem(nc, nr[match(pat(nc), pat(nr))])))
  }
  if (cc == "PAAD") {
    h <- add_sample(paad[(high_purity), .(patient, subtype = label_high_purity, ductal)])
    add(h[(ductal)], "69 high-purity ductal adenocarcinomas", "Sensitivity", "Published Moffitt clusters (high-purity samples)", "Some")
    add(h, "76 high-purity tumours, all histologies", "Sensitivity", "Published Moffitt clusters (high-purity samples)", "Some")
  }
  if (cc %chin% c("PAAD", "CRC")) patient_scores[[cc]] <- data.table(patient = pat(ids), tumour_sample = ids, as.data.table(v[ids, , drop = FALSE]))
}

## CRC, independent check: GSE39582 patients that were not used for training, against its 19 non-tumour mucosae
ph <- fread(file.path(geo_crc, "GSE39582_phenoData.csv"))
gse <- merge(fread(file.path(pilot, "validation_v3/inputs/gse39582_subtypeexplorer.tsv"), select = c("Sample_ID", "CMS"))[CMS %chin% paste0("CMS", 1:4)],
             ph[, .(Sample_ID = geo_accession, source_name_ch1)], by = "Sample_ID")
gse <- gse[grepl("(validation)", source_name_ch1, fixed = TRUE), .(sample = Sample_ID, subtype = CMS)]
mucosa <- ph[grepl("non tumoral", source_name_ch1, fixed = TRUE), geo_accession]
stopifnot(nrow(gse) == 104L, length(mucosa) == 19L)
p <- panel_of("CRC"); cls <- classes_of(p)
x <- read_array(file.path(geo_crc, "GSE39582_series_matrix.txt.gz"), c(gse$sample, mucosa))
stopifnot(all(c(p$gene_a, p$gene_b) %chin% rownames(x)))
v <- votes(rank_expression(x), p, cls)
saved <- held_out("CRC")                              # the saved held-out scores must be reproduced before they are used
stopifnot(setequal(saved$sample, gse$sample), max(abs(v[saved$sample, cls] - as.matrix(saved[, ..cls]))) < 1e-8)
out[[length(out) + 1L]] <- summarise_set(gse, v[mucosa, , drop = FALSE], v, cls, "CRC", "GSE39582 held-out patients and non-tumour mucosa",
                                         "Sensitivity", "Published CMS labels", "None", sprintf("%d/%d", nrow(p), nrow(p)), ARRAY)
sets <- rbindlist(out)
sets[, cancer := factor(cancer, CANCERS)]; setorder(sets, cancer, -role, patient_set, subtype)
sets[, role := factor(role, c("Main analysis", "Sensitivity"))]; setorder(sets, cancer, role, patient_set, subtype)
main <- sets[role == "Main analysis"]
stopifnot(nrow(main) == 19L, nrow(sets) == 19L + 2L * 15L + 4L * 5L + 2L * 2L + 2L * 3L)
stopifnot(sets[cancer == "HCC" & patient_set == "All labelled patients, RSEM matrix", all(abs(difference - c(57.5, -15, 46.25)) < EPS)])   # the earlier Fig. 1c values
wr(sets, "Supplementary_Data_1f_HumanDifference_PatientSets.csv")
setorder(hcc_scores, -tissue, subtype, patient)
stopifnot(nrow(hcc_scores) == 233L, hcc_scores[classifier_split == "Held out", .N] == 56L, !anyNA(hcc_scores))
wr(hcc_scores, "Supplementary_Data_1h_HCC_PatientScores_STAR_RSEM.csv")

## ---- 3 one row per patient (PAAD and CRC) --------------------------------------------------------------------
paad <- merge(paad, patient_scores$PAAD, by = "patient", all.x = TRUE)
crc  <- merge(crc, patient_scores$CRC, by = "patient", all.x = TRUE)
stopifnot(!anyNA(paad$tumour_sample), !anyNA(crc$tumour_sample))
## Fig. 7a,b use the patients loaded by run_v3_comprehensive_revision.R: the 142 PAAD classifier patients and, for
## CRC, the 63 TCGA training tumours. eligible_for_driver_frequencies means that the patient has the label used in
## Fig. 4a. Only patients who also have mutation data are counted; run_human_driver_frequencies.R adds that column.
paad[, `:=`(in_fig1c = ductal, eligible_for_driver_frequencies = ductal & high_purity, in_expression_programmes = ductal,
            label_status = fifelse(high_purity, "Both published labels", "All-sample label only"))]
crc[, `:=`(in_fig1c = !is.na(label_cmscaller), eligible_for_driver_frequencies = !is.na(label_cmscaller), in_expression_programmes = !is.na(label_published))]
sd1g <- rbind(paad, crc, fill = TRUE)
setnames(sd1g, c("Basal-like", "Classical"), c("score_Basal-like", "score_Classical"))
setnames(sd1g, paste0("CMS", 1:4), paste0("score_CMS", 1:4))
setcolorder(sd1g, c("cancer", "patient", "tumour_sample", "classifier_split", "label_status", "in_fig1c", "eligible_for_driver_frequencies", "in_expression_programmes", "histology", "purity_class",
                    "ductal", "high_purity", "label_all_samples", "label_high_purity", "label_cmscaller", "cmscaller_fdr", "label_published"))
setorder(sd1g, -cancer, patient)
stopifnot(sd1g[, sum(in_fig1c), by = cancer][match(c("PAAD", "CRC"), cancer), V1] == c(142L, 359L),
          sd1g[, sum(eligible_for_driver_frequencies), by = cancer][match(c("PAAD", "CRC"), cancer), V1] == c(69L, 359L), nrow(sd1g) == 530L,
          sd1g[, sum(in_expression_programmes), by = cancer][match(c("PAAD", "CRC"), cancer), V1] == c(142L, 63L), !anyDuplicated(sd1g[, .(cancer, patient)]))
wr(sd1g, "Supplementary_Data_1g_PAAD_CRC_PatientSets.csv")

## ---- 4 human columns of SD1 ------------------------------------------------------------------------------------
sd1 <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
keep_names <- names(sd1)
h <- main[, .(cancer = as.character(cancer), subtype, n_t = n_tumour, n_n = n_normal, t_med = tumour_median, n_med = normal_median,
              dif = difference, low = below_20, pct = pct_tumours_below_normal_median, set = paste0(patient_set, "; ", label_source))]
h <- h[sd1[, .(cancer, subtype)], on = .(cancer, subtype)]
stopifnot(nrow(h) == 19L, !anyNA(h$dif))
new <- data.table(n_t = h$n_t, n_n = h$n_n, t_med = round(h$t_med, 2), n_med = round(h$n_med, 2), dif = round(h$dif, 2), pct = round(h$pct, 1))
old <- sd1[, .(human_T_tcga_n, human_N_tcga_n, human_T_tcga_median, human_N_tcga_median, human_delta_TN, pct_human_T_below_N)]
other <- !sd1$cancer %chin% c("PAAD", "HCC")           # PAAD: patient set; HCC: expression matrix
for (k in seq_along(new)) if (any(abs(new[[k]][other] - old[[k]][other]) > 0.011)) stop("unexpected change outside PAAD and HCC: ", names(old)[k])
sd1[, `:=`(human_T_tcga_n = new$n_t, human_N_tcga_n = new$n_n, human_passes_20 = !h$low)]
sd1[!other, `:=`(human_T_tcga_median = new$t_med[!other], human_N_tcga_median = new$n_med[!other],
                 human_delta_TN = new$dif[!other], pct_human_T_below_N = new$pct[!other])]
sd1[, `:=`(subtype_class_by_human_TN = fifelse(h$low, "Human difference below +20", "Human difference at least +20"),
           described_as_differentiated = paste(cancer, subtype) %chin% DIFFERENTIATED[, paste(cancer, subtype)], human_patient_set = h$set)]
setcolorder(sd1, c(setdiff(keep_names, c("described_as_differentiated", "human_patient_set")), "described_as_differentiated", "human_patient_set"))
stopifnot(sum(sd1$described_as_differentiated) == 5L, sd1[(described_as_differentiated), all(!human_passes_20)])
wr(sd1, "Supplementary_Data_1_SixCancer_TwoAxis.csv")

## ---- 5 TCGA iCluster rows of SD11 (Supplementary Fig. 4b) --------------------------------------------------------
## The other four taxonomies were trained and tested on the RSEM matrix, so they do not change.
sd11 <- rd("Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")
i <- match(paste("TCGA iCluster", sd1$subtype[sd1$cancer == "HCC"]), paste(sd11$taxonomy, sd11$subtype)); hc <- sd1[cancer == "HCC"]
stopifnot(length(i) == 3L, !anyNA(i))
sd11[i, `:=`(human_T_median = hc$human_T_tcga_median, human_N_median = hc$human_N_tcga_median,
             human_delta_TN = hc$human_delta_TN, pct_human_T_below_N = hc$pct_human_T_below_N)]
fwrite(sd11, file.path(sd_dir, "Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv"))

cat(sprintf("\nBelow +20 in the main analysis (%d of 19): %s\n", sum(!sd1$human_passes_20),
            sd1[human_passes_20 == FALSE, paste(sprintf("%s %s %+.2f", cancer, subtype, human_delta_TN), collapse = "; ")]))
print(dcast(sets[cancer %in% c("PAAD", "CRC")], cancer + subtype ~ patient_set, value.var = "difference"))
