#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
manuscript <- dirname(normalizePath(script))
atlas <- dirname(manuscript)
project <- normalizePath(file.path(atlas, "../../../../.."))
inputs <- file.path(atlas, "inputs")
prior <- file.path(manuscript, "model_validation")
out <- file.path(manuscript, "input_unit_audit")
dir.create(out, showWarnings = FALSE)
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
ens <- orthologues(map_file, "ensembl_gene_id")
symbols <- orthologues(map_file, "external_gene_name")
cancers <- c("HCC", "CRC", "BRCA", "PAAD")
panels <- setNames(lapply(cancers, function(cancer) {
  fread(file.path(atlas, paste0(cancer, "_learned_gene_pairs.csv")))
}), cancers)
panel_genes <- function(panel) sort(union(panel$gene_a, panel$gene_b))
unversion <- function(x) sub("\\.[0-9]+$", "", x)

needed <- ens[symbol %chin% unique(unlist(lapply(panels, panel_genes))), .(gene = mouse, symbol)]
annotation <- fread(file.path(inputs, "wgEncodeGencodeAttrsVM25.txt.gz"), header = FALSE, select = c(1L, 5L))
setnames(annotation, c("genecode_id", "transcript"))
annotation[, gene := unversion(genecode_id)]
annotation <- unique(annotation[gene %chin% needed$gene, .(gene, transcript)])
models <- fread(file.path(inputs, "wgEncodeGencodeCompVM25.txt.gz"), header = FALSE,
                select = c(2L, 3L, 9L, 10L, 11L))
setnames(models, c("transcript", "chromosome", "exons", "starts", "ends"))
models <- models[grepl("^chr([0-9]+|X|Y|M)$", chromosome) & transcript %chin% annotation$transcript]
stopifnot(!anyDuplicated(models$transcript))
models <- merge(annotation, models, by = "transcript")
exons <- models[, {
  lo <- as.integer(strsplit(starts, ",", fixed = TRUE)[[1L]])
  hi <- as.integer(strsplit(ends, ",", fixed = TRUE)[[1L]])
  stopifnot(length(lo) == exons, length(hi) == exons, all(lo < hi))
  .(lo = lo, hi = hi)
}, by = .(gene, transcript, chromosome)]
transcript_lengths <- exons[, .(length = sum(hi - lo)), by = .(gene, transcript)]
lengths <- transcript_lengths[, .(median_spliced = median(length), transcripts = .N), by = gene]
union_lengths <- exons[, .(union_exons = sum(IRanges::width(IRanges::reduce(IRanges::IRanges(lo + 1L, hi))))),
                      by = .(gene, chromosome)][, .(union_exons = sum(union_exons)), by = gene]
lengths <- merge(needed, merge(lengths, union_lengths, by = "gene"), by = "gene")
stopifnot(!anyDuplicated(lengths$symbol), all(lengths$median_spliced > 0), all(lengths$union_exons >= lengths$median_spliced))
fwrite(lengths, file.path(out, "m25_gene_lengths.csv"))

counts_matrix <- function(filename, id, meta, map, key = unversion) {
  x <- fread(file.path(inputs, filename), select = c(id, meta$column))
  stopifnot(identical(names(x), c(id, meta$column)))
  gene <- key(x[[id]])
  measured <- gene %chin% map$mouse
  stopifnot(!anyDuplicated(gene[measured]), !anyDuplicated(meta$sample), !anyDuplicated(meta$column))
  values <- as.matrix(x[measured, meta$column, with = FALSE])
  stopifnot(all(is.finite(values)), all(values >= 0))
  colnames(values) <- meta$sample
  symbol_matrix(values, gene[measured], map, "mouse")
}

evaluate <- function(cancer, expression, meta, previous = NULL, tpm = NULL) {
  stopifnot(identical(colnames(expression), meta$sample), all(is.finite(expression)), all(expression >= 0))
  panel <- panels[[cancer]]
  classes <- sort(union(panel$class_a, panel$class_b))
  stopifnot(all(panel_genes(panel) %chin% rownames(expression)))
  original <- votes(expression, panel, classes)
  if (!is.null(previous)) {
    expected <- as.matrix(previous[match(meta$sample, sample), ..classes])
    stopifnot(all(abs(original - expected) < 1e-9),
              identical(unname(predict_votes(original)), previous$candidate[match(meta$sample, previous$sample)]))
  }
  available <- if (is.null(tpm)) rownames(expression) else intersect(rownames(expression), rownames(tpm))
  measured <- intersect(available, lengths$symbol)
  panel <- panel[gene_a %chin% measured & gene_b %chin% measured]
  used <- panel_genes(panel)
  coverage <- panel[, .N, by = .(class_a, class_b)]
  stopifnot(nrow(coverage) == choose(length(classes), 2L), min(coverage$N) >= 15L)
  values <- expression[used, , drop = FALSE]
  len <- lengths[match(used, symbol)]
  units <- list(Counts = values,
                `Spliced-length proxy` = sweep(values, 1L, len$median_spliced, "/"),
                `Union-exon proxy` = sweep(values, 1L, len$union_exons, "/"))
  if (!is.null(tpm)) units$TPM <- tpm[used, meta$sample, drop = FALSE]
  scaled <- sweep(values, 2L, colSums(expression) / 1e6, "/")
  stopifnot(identical(votes(values, panel, classes), votes(log1p(scaled), panel, classes)))
  before <- sign(values[panel$gene_a, , drop = FALSE] - values[panel$gene_b, , drop = FALSE])
  before_scores <- votes(values, panel, classes)
  initial_type <- unname(predict_votes(before_scores))
  if (nrow(panel) == nrow(panels[[cancer]])) stopifnot(identical(initial_type, unname(predict_votes(original))))
  rbindlist(lapply(names(units), function(unit) {
    x <- units[[unit]]
    score <- votes(x, panel, classes)
    type <- unname(predict_votes(score))
    result <- data.table(meta, as.data.table(score), cancer, unit, pairs = nrow(panel),
                         candidate = type, count_candidate = initial_type,
                         altered_pairs = unname(colSums(sign(x[panel$gene_a, , drop = FALSE] -
                                                              x[panel$gene_b, , drop = FALSE]) != before)))
    if (cancer == "BRCA") result[, luminal_margin := pmax(LumA, LumB) - pmax(Basal, Her2)]
    result
  }))
}

paired_meta <- read_series_fields(file.path(inputs, "GSE130472_series_matrix.txt.gz"),
                                  c("geo_accession", "title", "characteristics_ch1", "source_name_ch1"),
                                  c(characteristics_ch1 = "treatment: "))
stopifnot(nrow(paired_meta) == 52L, all(paired_meta$source_name_ch1 == "Mammary tumor"))
paired <- paired_meta[, .(sample = geo_accession, column = sub(":.*$", "", title), cohort = "GSE130472",
                          model = "4T1", context = sub("^treatment: ", "", characteristics_ch1))]
stopifnot(paired[context == "Isotype", .N] == 14L)
paired_result <- evaluate("BRCA", counts_matrix("GSE130472_rawcounts.csv.gz", "ensemblid", paired, ens), paired,
                           tpm = counts_matrix("GSE130472_tpm.csv.gz", "ensemblid", paired, ens))

old <- fread(file.path(atlas, "BRCA_mouse_sample_scores.csv"))
meta <- old[, .(sample, column = title, cohort, model, context = site, model_type)]
brca_old <- evaluate("BRCA", counts_matrix("GSE223630_gene_counts.txt.gz", "V1", meta, symbols), meta, old)
new <- fread(file.path(prior, "breast_mouse_cohort_sample_scores.csv"))[cohort == "GSE304115"]
meta <- new[, .(sample, column, cohort, model, context = "Untreated")]
brca_new <- evaluate("BRCA", counts_matrix("GSE304115_salmon_quant_raw_all_samples.txt.gz", "Gene", meta, symbols), meta, new)
phenotype <- fread(file.path(prior, "brca_GSE206068_phenotype_sample_scores.csv"))
meta <- phenotype[, .(sample, column = count_column, cohort = "GSE206068", model, context = model_ihc)]
brca_phenotype <- evaluate("BRCA", counts_matrix("GSE206068_RawCountFile_rsemgenes.txt.gz", "gene_id", meta, ens,
                                                key = function(x) sub("[._].*$", "", x)), meta, phenotype)
pymt <- read_pymt_carcinomas(inputs, map_file)
pymt_prior <- fread(file.path(atlas, "BRCA_PyMT_cross_study_sample_scores.csv"))[cohort == "GSE76772"]
brca_pymt <- evaluate("BRCA", pymt$expression, pymt$meta[, .(sample, cohort, model = "MMTV-PYMT", context = stage)], pymt_prior)

hcc <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
hcc_raw <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))[, hcc$sample, drop = FALSE]
hcc_expression <- symbol_matrix(hcc_raw, rownames(hcc_raw), symbols, "mouse")
hcc_result <- evaluate("HCC", hcc_expression, hcc[, .(sample, cohort, model, context = site, model_type)], hcc)

crc <- fread(file.path(atlas, "CRC_mouse_sample_scores.csv"))[site != "Small Intestine"]
crc_inputs <- file.path(dirname(atlas), "pancancer_mouse_subtype_pilot_2026-11-24")
crc_data <- load_crc(project, crc_inputs, map_file)
crc_result <- evaluate("CRC", crc_data$mouse[, crc$sample, drop = FALSE],
                       crc[, .(sample, cohort, model, context = site, model_type)], crc)

paad <- fread(file.path(atlas, "PAAD_mouse_sample_scores.csv"))[site != "25-week pancreas, lesion status uncertain"]
paad_data <- read_paad_mouse(inputs, map_file)
paad_result <- evaluate("PAAD", paad_data$mouse[, paad$sample, drop = FALSE],
                        paad[, .(sample, cohort, model, context = site, model_type)], paad)

scores <- rbindlist(list(paired_result, brca_old, brca_new, brca_phenotype, brca_pymt, hcc_result, crc_result, paad_result), fill = TRUE)
counts <- scores[unit != "Counts", .(profiles = .N, changed = sum(candidate != count_candidate),
                                      median_altered_pairs = median(altered_pairs)), by = .(cancer, cohort, unit, pairs)]
totals <- scores[unit != "Counts" & cohort != "GSE130472" & context != "Normal gland",
                 .(profiles = .N, changed = sum(candidate != count_candidate), median_altered_pairs = median(altered_pairs)),
                 by = .(cancer, unit, pairs)]
paired_summary <- scores[cohort == "GSE130472", .(profiles = .N, changed = sum(candidate != count_candidate),
                                                 median_altered_pairs = median(altered_pairs)), by = .(context, unit, pairs)]

paired_tpm <- scores[cohort == "GSE130472" & unit == "TPM", .(sample, tpm_candidate = candidate, tpm_margin = luminal_margin)]
paired_agreement <- merge(scores[cohort == "GSE130472" & unit != "TPM"], paired_tpm, by = "sample")[,
  .(n = .N, different_from_tpm = sum(candidate != tpm_candidate),
    median_signed_margin_difference = median(luminal_margin - tpm_margin),
    median_absolute_margin_difference = median(abs(luminal_margin - tpm_margin))), by = .(unit)]

# The main atlas keeps its published grouping, including pancreatic pathological grades.
atlas_only <- scores[
  cancer != "BRCA" | cohort == "GSE223630"]
group_keys <- c("cancer", "cohort", "model", "context", "model_type")
new_group_calls <- rbindlist(lapply(cancers, function(key) {
  panel <- panels[[key]]
  classes <- sort(union(panel$class_a, panel$class_b))
  subset <- atlas_only[cancer == key]
  medians <- subset[, c(list(n = .N), lapply(.SD, median)), by = c(group_keys, "unit"), .SDcols = classes]
  medians[, candidate := unname(predict_votes(as.matrix(.SD))), .SDcols = classes]
  medians
}), fill = TRUE)
labels_by_unit <- dcast(new_group_calls, cancer + cohort + model + context + model_type + n ~ unit,
                        value.var = "candidate")
labels_by_unit[, unit_sensitive := Counts != `Spliced-length proxy` | Counts != `Union-exon proxy`]
labels_by_unit[, unique_consensus := fifelse(!unit_sensitive & Counts != "Tie", Counts, NA_character_)]
stopifnot(nrow(labels_by_unit) == 78L, sum(labels_by_unit$n) == 450L)
atlas_agreement <- labels_by_unit[, .(model_groups = .N, matching_unique = sum(!is.na(unique_consensus)),
                                       unit_sensitive = sum(unit_sensitive)), by = cancer]

rank_long <- rbindlist(lapply(cancers, function(key) {
  panel <- panels[[key]]
  classes <- sort(union(panel$class_a, panel$class_b))
  x <- melt(new_group_calls[cancer == key], id.vars = c(group_keys, "n", "unit"), measure.vars = classes,
            variable.name = "subtype", value.name = "median_score", variable.factor = FALSE)
  x[, rank := frank(-round(median_score, 8L), ties.method = "min"), by = .(subtype, unit)]
  x
}))
rank_by_unit <- dcast(rank_long, cancer + cohort + model + context + model_type + n + subtype ~ unit,
                     value.var = "rank")
setnames(rank_by_unit, c("Counts", "Spliced-length proxy", "Union-exon proxy"),
         c("count_rank", "spliced_proxy_rank", "exon_union_proxy_rank"))
rank_by_unit <- merge(rank_by_unit, labels_by_unit[, c(group_keys, "unique_consensus"), with = FALSE],
                      by = group_keys, sort = FALSE)
rank_by_unit[, same_top_two := pmax(count_rank, spliced_proxy_rank, exon_union_proxy_rank) <= 2L]
rank_by_unit[, target_is_consensus := !is.na(unique_consensus) & subtype == unique_consensus]
setorder(rank_by_unit, cancer, subtype, count_rank, cohort, model)
previous_ranks <- fread(file.path(manuscript, "Table_S3_model_subtype_evidence.csv"))
setnames(previous_ranks, "site", "context")
rank_keys <- c(group_keys, "subtype")
matched <- merge(rank_by_unit, previous_ranks[, c(rank_keys, "rank_for_human_subtype"), with = FALSE],
                 by = rank_keys)
stopifnot(nrow(matched) == nrow(rank_by_unit), nrow(matched) == nrow(previous_ranks),
          all(matched$count_rank == matched$rank_for_human_subtype))

fwrite(scores, file.path(out, "sample_scores.csv"))
fwrite(counts, file.path(out, "cohort_summary.csv"))
fwrite(totals, file.path(out, "cancer_summary.csv"))
fwrite(paired_summary, file.path(out, "paired_4T1_summary.csv"))
fwrite(paired_agreement, file.path(out, "paired_4T1_TPM_agreement.csv"))
fwrite(labels_by_unit, file.path(out, "atlas_model_group_input_sensitivity.csv"))
fwrite(atlas_agreement, file.path(out, "atlas_model_group_consensus_summary.csv"))
fwrite(rank_by_unit, file.path(out, "atlas_target_subtype_rank_sensitivity.csv"))
print(totals)
print(paired_summary)
print(paired_agreement)
print(atlas_agreement)
print(rank_by_unit[same_top_two & target_is_consensus,
                   .(cancer, subtype, cohort, model, n, count_rank, spliced_proxy_rank, exon_union_proxy_rank)])
print(scores[cancer == "BRCA" & cohort %chin% c("GSE206068", "GSE130472"),
             .(n = .N, margin = median(luminal_margin)), by = .(cohort, context, unit, candidate)])
