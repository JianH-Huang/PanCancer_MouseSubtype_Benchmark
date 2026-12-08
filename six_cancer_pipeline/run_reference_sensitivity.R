#!/usr/bin/env Rscript
# Rebuild the post hoc LUAD unit comparisons, TCGA-LIHC pairs and Fig. 1c diagnostic.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
self <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
pipeline <- dirname(normalizePath(self))
release <- normalizePath(file.path(pipeline, "../../.."))
base <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(release, "../..")))
project <- normalizePath(file.path(base, "../../../../.."))
sd <- Sys.getenv("PANCANCER_SD_DIR", file.path(release, "supplementary_data"))     # set it to update a copy of the tables
source(file.path(pipeline, "core_helpers/read_expression.R"))
source(file.path(pipeline, "core_helpers/gene_order_scores.R"))
read_sd <- function(name) fread(file.path(sd, name))
write_sd <- function(x, name) fwrite(x, file.path(sd, name))

atlas <- read_sd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
atlas[, cancer_median_top := median(score), by = cancer]
baseline <- atlas[, .(cancer, subtype, human_delta_TN, score, primary_normal_score,
                      cancer_median_top, observed_delta = primary_specificity,
                      substituted_delta = cancer_median_top - primary_normal_score)]
baseline[, `:=`(observed_rho = cor(human_delta_TN, observed_delta, method = "spearman"),
                substituted_rho = cor(human_delta_TN, substituted_delta, method = "spearman"))]
write_sd(baseline, "Supplementary_Data_1j_TissueBaseline.csv")

hcc <- read_sd("Supplementary_Data_1h_HCC_PatientScores_STAR_RSEM.csv")
stopifnot(all(substr(hcc$star_sample, 1, 12) == hcc$patient), !anyDuplicated(hcc[, .(patient, tissue)]))
tumours <- hcc[tissue == "Tumour"]
normals <- hcc[tissue != "Tumour"]
pairs <- merge(tumours, normals, by = "patient", suffixes = c("_tumour", "_liver"))
per_patient <- pairs[, {
  key <- paste0("STAR_", .BY$subtype_tumour)
  data.table(patient, classifier_split = classifier_split_tumour,
             rsem_tumour = get(paste0("RSEM_", .BY$subtype_tumour, "_tumour")),
             rsem_liver = get(paste0("RSEM_", .BY$subtype_tumour, "_liver")), tumour_sample = star_sample_tumour, liver_sample = star_sample_liver,
             tumour_score = get(paste0(key, "_tumour")), liver_score = get(paste0(key, "_liver")))
}, by = subtype_tumour]
setnames(per_patient, "subtype_tumour", "subtype")
per_patient[, `:=`(difference = tumour_score - liver_score, rsem_difference = rsem_tumour - rsem_liver)]
setorder(per_patient, subtype, patient)
stopifnot(nrow(per_patient) == 46, !anyDuplicated(per_patient$patient))
write_sd(per_patient, "Supplementary_Data_6k_HCC_PairedPatients.csv")

panel <- fread(file.path(pipeline, "../locked_panels/LUAD_learned_gene_pairs.csv"))
genes <- unique(c(panel$gene_a, panel$gene_b))
map_path <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
map <- orthologues(map_path, "external_gene_name")[symbol %chin% genes]
txfile <- function(name) paste("gzip -dc", shQuote(file.path(base, "inputs", name)))
tx <- fread(cmd = txfile("wgEncodeGencodeCompVM25.txt.gz"), select = c(2,10,11,13),
            col.names = c("tx", "starts", "ends", "mouse"))[mouse %chin% map$mouse]
bounds <- function(x) as.numeric(strsplit(sub(",$", "", x), ",", fixed = TRUE)[[1L]])
tx[, length_bp := mapply(function(s, e) sum(bounds(e) - bounds(s)), starts, ends)]
attrs <- fread(cmd = txfile("wgEncodeGencodeAttrsVM25.txt.gz"), header = FALSE, select = c(5,7),
               col.names = c("tx", "biotype"))
tx[attrs, on = "tx", biotype := i.biotype]
lens <- merge(tx[, .(all = median(length_bp), coding = median(length_bp[biotype == "protein_coding"])),
                 by = mouse], map[, .(mouse, symbol)], by = "mouse")[, .(all = median(all), coding = median(coding)), by = symbol]
lens <- lens[match(genes, symbol)]
stopifnot(identical(lens$symbol, genes), all(is.finite(lens$all)), all(is.finite(lens$coding)))
z <- readRDS(file.path(base, "expansion_6cancer_2026-11-29/results/luad_prad_expression_bundle.rds"))$LUAD
meta <- as.data.table(z$mouse_meta)
mat <- z$mouse[genes, meta$sample, drop = FALSE]
deposited_fpkm <- meta$cohort %chin% c("GSE84447", "GSE164758")
stopifnot(all(meta$cohort %chin% c("GSE84447", "GSE164758", "GSE193895", "GSE293599")), !anyNA(mat))
classes <- sort(unique(c(panel$class_a, panel$class_b)))
units <- c("Deposited", "Length_all", "Length_coding", "Count_proxy_all", "Count_proxy_coding")
scores <- rbindlist(lapply(units, function(u) {
  m <- mat
  len <- if (endsWith(u, "_coding")) lens$coding else lens$all
  if (startsWith(u, "Length_")) m[, !deposited_fpkm] <- m[, !deposited_fpkm, drop = FALSE] / len
  if (startsWith(u, "Count_proxy_")) m[, deposited_fpkm] <- m[, deposited_fpkm, drop = FALSE] * len
  cbind(meta, units = u, as.data.table(round(votes(m, panel, classes), 10)))
}))
# Re-express source rows before orthologue collapse, using the lengths used by HOMER.
raw <- fread(file.path(base, "expansion_6cancer_2026-11-29/mouse/luad/GSE164758_primary_tumors_fpkm.txt.gz"))
cols <- names(raw)[9:ncol(raw)]
x <- as.matrix(raw[, ..cols])
symbols <- sub("\\|.*$", "", raw[["Annotation/Divergence"]])
keep <- apply(x, 1L, function(v) all(is.finite(v))) & symbols %chin% map$mouse
x <- x[keep, , drop = FALSE]
submitted <- raw$Length[keep]
stopifnot(all(is.finite(submitted)), all(submitted > 0))
colnames(x) <- paste0("GSE164758_", sub("Aligned\\.out\\.sam FPKM$", "", cols))
native_matrix <- function(values) symbol_matrix(values, symbols[keep], map, "mouse")[genes, , drop = FALSE]
source_fpkm <- native_matrix(x)
stopifnot(max(abs(source_fpkm - mat[genes, colnames(x)])) < 1e-9)
source_proxy <- native_matrix(x * submitted)

native <- copy(scores[units == "Count_proxy_all"])
v <- as.data.table(votes(source_proxy, panel, classes))
ix <- match(native[cohort == "GSE164758", sample], colnames(source_proxy))
stopifnot(!anyNA(ix), length(ix) == ncol(source_proxy))
native[cohort == "GSE164758", (classes) := v[ix, classes, with = FALSE]]
native[, units := "Count_proxy_source"]
scores <- rbind(scores, native)
original <- read_sd("Supplementary_Data_2b_Core_SampleScores.csv")[cancer == "LUAD"]
by_sample <- melt(scores[units == "Deposited"], id.vars = "sample", measure.vars = classes,
                  variable.name = "subtype", value.name = "recomputed")
check <- merge(original, by_sample, by = c("sample", "subtype"))
stopifnot(!anyDuplicated(by_sample[, .(sample, subtype)]), nrow(check) == nrow(original),
          nrow(check) == ncol(mat) * length(classes), max(abs(check$score - check$recomputed)) < 1e-9)
write_sd(scores, "Supplementary_Data_2d_LUAD_UnitSampleScores.csv")

# Patient benchmark and eligible primary tumour pool are held fixed across unit conventions.
patient_median <- atlas[cancer == "LUAD" & subtype == "Prox_Prolif", human_median]
normal_pp <- scores[model == "Normal_Lung", .(pooled_normal_median = median(Prox_Prolif)), by = units]
groups <- scores[site == "Primary lung tumor", .(n = .N, score = median(Prox_Prolif)),
                 by = .(units, cohort, model, site, model_type)][n >= 3]
groups <- merge(groups, normal_pp, by = "units")
groups[, `:=`(patient_median = patient_median,
             passes = score >= pooled_normal_median + 20 & score >= patient_median - 20)]
groups[, `:=`(rank = frank(-score, ties.method = "min"), eligible = .N, n_passing = sum(passes),
             p_pass_random_six = phyper(0, sum(passes), .N - sum(passes), 6, lower.tail = FALSE)), by = units]
groups[, minimum_passing_score := pmax(patient_median - 20, pooled_normal_median + 20)]
setorder(groups, units, rank, cohort, model)
write_sd(groups, "Supplementary_Data_2f_LUAD_ProxProlifCandidates.csv")

# Leave-one-patient-out thresholds and a symmetric length-normalisation check.
# TCGA-LUAD cBioPortal RSEM input is linear here (the cross-organ TCGAplot matrix is separate).
held <- as.data.table(z$human_meta)[split == "holdout"]
h <- z$human[genes, held$sample, drop = FALSE]
raw_held <- fread(file.path(base, "expansion_6cancer_2026-11-29/results/LUAD_human_holdout_scores.csv"))
human_score <- function(m) as.data.table(votes(m, panel, classes))
stopifnot(max(abs(as.matrix(human_score(h)) - as.matrix(raw_held[match(held$sample, sample), ..classes]))) < 1e-9)
idfile <- tempfile()
writeLines(unique(map$human_id), idfile)
gtf <- file.path(project, "Homo_sapiens.GRCh38.113.chr.gtf.gz")
# Ensembl GTF attributes begin with gene_id; a hash lookup avoids scanning the file once per ID.
extract <- 'NR==FNR {ids[$1]=1; next} $3=="exon" {split($9,a,"\\""); if (a[2] in ids) print $4"\\t"$5"\\t"$9}'
flt <- paste("gzip -dc", shQuote(gtf), "| LC_ALL=C awk -F'\\t'", shQuote(extract), shQuote(idfile), "-")

ex <- fread(cmd = flt, header = FALSE, quote = "", sep = "\t", col.names = c("start", "end", "attrs"))
unlink(idfile)
field <- function(k) sub(sprintf('.*%s "([^"]+)".*', k), "\\1", ex$attrs)
ex[, `:=`(human_id = field("gene_id"), tx = field("transcript_id"), kind = field("transcript_biotype"))]
txh <- ex[, .(bp = sum(end - start + 1)), by = .(human_id, tx, kind)]
hl <- merge(map, txh[, .(all = median(bp), coding = median(bp[kind == "protein_coding"])), by = human_id], by = "human_id")[match(genes, symbol)]
stopifnot(identical(hl$symbol, genes), all(is.finite(hl$all)), all(is.finite(hl$coding)))
hs <- rbindlist(lapply(c("Deposited", "Length_all", "Length_coding"), function(u) {
  den <- switch(u, Deposited = 1, Length_all = hl$all, Length_coding = hl$coding)
  cbind(held[, .(patient, sample, reference = class)], human_units = u, human_score(h / den))
}))
pp <- hs[reference == "Prox_Prolif"]
calibrate <- function(pool, definition, patient_units, omitted = NA_character_) {
  pat <- pp[human_units == patient_units & (is.na(omitted) | patient != omitted), Prox_Prolif]
  pool[, {
    threshold <- max(median(pat) - 20, first(pooled_normal_median) + 20)
    yes <- score >= threshold
    data.table(analysis = definition, human_units = patient_units, omitted_patient = omitted,
               patient_n = length(pat), patient_median = median(pat), patient_q25 = as.numeric(quantile(pat, .25)),
               normal_median = first(pooled_normal_median), threshold = threshold, eligible_groups = .N,
               qualifying_groups = sum(yes), p_random_six = phyper(0, sum(yes), .N - sum(yes), 6, lower.tail = FALSE),
               top_model = model[which.min(rank)], egfr_on_passes = yes[model == "EGFR_L858R;Rb1;Trp53 (EGFR_ON)"])
  }, by = .(mouse_units = units)]
}
comparisons <- rbindlist(c(list(calibrate(groups, "Fixed patient reference", "Deposited")),
                           lapply(pp[human_units == "Deposited", patient], function(id)
                             calibrate(groups, "Leave one patient out", "Deposited", id)),
                           lapply(c("Length_all", "Length_coding"), function(u)
                             calibrate(groups[units == u], "Both species length-normalised", u))))
write_sd(comparisons, "Supplementary_Data_2g_LUAD_PatientThresholdSensitivity.csv")
write_sd(hs, "Supplementary_Data_2h_LUAD_HeldoutScoresByUnit.csv")

set.seed(1947)
bootstrap_medians <- function(x) apply(matrix(sample(x, length(x) * 100000L, replace = TRUE),
                                                nrow = length(x)), 2, median)
tru <- scores[units != "Count_proxy_source", {
  tumour <- TRU[cohort == "GSE84447" & model == "Kras;Trp53 (TnonMet)"]
  tb <- bootstrap_medians(tumour)
  rbindlist(lapply(c("GSE84447", "GSE193895"), function(ref) {
    normal <- TRU[model == "Normal_Lung" & cohort == ref]
    interval <- quantile(tb - bootstrap_medians(normal), c(.025, .975), names = FALSE)
    data.table(reference_cohort = ref, n_tumour = length(tumour), n_normal = length(normal),
               tumour_median = median(tumour), normal_median = median(normal),
               difference = median(tumour) - median(normal), ci_low = interval[1], ci_high = interval[2])
  }))
}, by = units]
write_sd(tru, "Supplementary_Data_2e_LUAD_TRU_ReferencesByUnit.csv")


# Keep the new figure statistics discoverable through the existing annotation index.
ann <- read_sd("Supplementary_Data_12_Figure_Annotations.csv")
new_rows <- rbindlist(list(
  tru[, .(figure = "SuppFig6a", stat_key = paste(units, reference_cohort, sep = "_"),
          test = "Conditional two-arm percentile bootstrap", n = n_tumour, effect = difference,
          ci_or_extra = sprintf("lower=%g|upper=%g|normal_n=%d", ci_low, ci_high, n_normal))],
  groups[rank == 1, .(figure = "SuppFig6b", stat_key = units, test = "Top eligible primary tumour group",
                      n = eligible, effect = score, ci_or_extra = paste(cohort, model, n_passing, sep = "|"))],
  per_patient[, .(figure = "SuppFig6c", stat_key = first(subtype), test = "Median paired difference",
                  n = .N, effect = median(difference),
                  ci_or_extra = sprintf("lower=%d|equal=%d|higher=%d", sum(difference < 0), sum(difference == 0), sum(difference > 0))), by = subtype][, subtype := NULL],
  baseline[, .(figure = "Fig1c", stat_key = "within_cancer_constant_mouse_tumour", test = "Descriptive Spearman",
                n = .N, effect = first(substituted_rho), ci_or_extra = "SD1j")]
))
ann <- ann[!new_rows, on = .(figure, stat_key)]
new_rows[, adj_scope := "Descriptive"]
write_sd(rbindlist(list(ann, new_rows), use.names = TRUE, fill = TRUE), "Supplementary_Data_12_Figure_Annotations.csv")
