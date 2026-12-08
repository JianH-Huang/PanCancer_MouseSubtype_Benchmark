#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
manuscript <- dirname(dirname(out))
atlas <- dirname(manuscript)
project <- normalizePath(file.path(atlas, "../../../../.."))
bulk <- file.path(project, "mus", "bulk")
sp <- file.path(project, "SP2_PanMouse_HumanSubtype", "atlas_expansion")
dest <- file.path(out, "data")
dir.create(dest, showWarnings = FALSE)
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))

classes <- c("iC1", "iC2", "iC3")
panel <- fread(file.path(atlas, "HCC_learned_gene_pairs.csv"))
lookup <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
map_symbol <- orthologues(lookup, "external_gene_name")
map_id <- orthologues(lookup, "ensembl_gene_id")
read_bulk <- function(path) fread(cmd = paste("gzip -dc", shQuote(file.path(bulk, path))))
score <- function(matrix, pairs) as.data.table(votes(matrix, pairs, classes), keep.rownames = "sample")
median_scores <- function(x, group) x[, c(list(n = .N), lapply(.SD, median)), by = group, .SDcols = classes]

# The GEO title assigns tumour and peritumour profiles to the same replicate ID.
raw <- read_bulk("GSE215098_core_table_gene.txt.gz")
counts <- names(raw)[startsWith(names(raw), "read_count_")]
mapped <- symbol_matrix(as.matrix(raw[, ..counts]), raw[[3L]], map_symbol, "mouse")
colnames(mapped) <- sub("^read_count_", "", colnames(mapped))
soft <- readLines(gzfile(file.path(sp, "geo_meta", "GSE215098.txt.gz")), warn = FALSE)
tags <- sub("^!Sample_title = ", "", grep("^!Sample_title = ", soft, value = TRUE))
gsm <- sub("^\\^SAMPLE = ", "", grep("^\\^SAMPLE = ", soft, value = TRUE))
public_meta <- data.table(sample = sub(",.*", "", tags), gsm,
                         state = fifelse(grepl(",Tu_", tags), "Tumour", "Reference"),
                         pair = sub("^.*,(?:Tu|Pe)_([FM] replicate [0-9]+)$", "\\1", tags, perl = TRUE))
stopifnot(nrow(public_meta) == 28L, all(grepl(",(Tu|Pe)_", tags)),
          setequal(public_meta$sample, colnames(mapped)),
          uniqueN(public_meta$pair) == 14L, all(table(public_meta$pair, public_meta$state) == 1L))
stopifnot(all(c(panel$gene_a, panel$gene_b) %chin% rownames(mapped)))
public <- merge(public_meta, score(mapped, panel), by = "sample")
core <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
meta <- read_hcc_labels(project)
atlas_public <- merge(core[cohort == "GSE215098"], meta[, .(sample, gsm = GSM)], by = "sample")
atlas_public <- atlas_public[match(public[state == "Tumour", gsm], gsm)]
stopifnot(isTRUE(all.equal(as.matrix(atlas_public[, ..classes]), as.matrix(public[state == "Tumour", ..classes]))))
public[, `:=`(cohort = "GSE215098", reference = "Paired peritumour")]

compilation <- read_hcc_control_table(file.path(manuscript, "model_validation", "mouse_tissue_control_scores.csv"))
local_ids <- meta[geo_accession == "This study" & GENOMTYPE %chin% c("Alb-cre", "MYC_Alb"), sample]
local <- compilation[cancer == "HCC" & cohort == "This study" & sample %chin% local_ids,
                     .(sample, state = fifelse(state == "Tumor", "Tumour", "Reference"),
                       cohort, reference = "Alb-Cre only", iC1, iC2, iC3)]
stopifnot(nrow(local) == 10L, all(table(local$state) == 5L))
alb_scores <- rbindlist(list(public, local), use.names = TRUE, fill = TRUE)
alb_group <- median_scores(alb_scores, c("cohort", "state", "reference"))
alb_pair <- dcast(public, pair ~ state, value.var = classes)
for (k in classes) alb_pair[, (paste0(k, "_difference")) := get(paste0(k, "_Tumour")) - get(paste0(k, "_Reference"))]

# Use the identical measurable 59-pair subset in the two DEN cohorts.
raw_a <- read_bulk("GSE137407_raw_counts.txt.gz")
an <- paste0("N", 1:12)
at <- paste0("T", 17:21)
acol <- c(an, at)
ma <- symbol_matrix(as.matrix(raw_a[, ..acol]), raw_a$geneSymbol, map_symbol, "mouse")
raw_b <- read_bulk("count/GSE67790_WT_DEN-WT_Smyd3KO_DEN-Smyd3KO_norm_counts.txt.gz")
bn <- paste0("WT_BR", 1:3)
bt <- paste0("DEN_WT_BR", 1:3)
bcol <- c(bn, bt)
mb <- symbol_matrix(as.matrix(raw_b[, ..bcol]), raw_b$gene_id, map_id, "mouse")
common <- intersect(rownames(ma), rownames(mb))
den_panel <- panel[gene_a %chin% common & gene_b %chin% common]
stopifnot(nrow(den_panel) == 59L)
den_scores <- rbindlist(list(
  score(ma, den_panel)[, `:=`(cohort = "GSE137407", reference = "Control-diet liver",
          state = fifelse(sample %chin% an, "Reference", "DEN-exposed"),
          gsm = paste0("GSM", c(4078645:4078656, 4078684:4078688)))],
  score(mb, den_panel)[, `:=`(cohort = "GSE67790", reference = "Untreated WT liver",
          state = fifelse(sample %chin% bn, "Reference", "DEN-exposed"),
          gsm = paste0("GSM", c(1656142:1656144, 1656148:1656150)))])
)
den_group <- median_scores(den_scores, c("cohort", "state", "reference"))

contrast <- function(summary, treated) {
  r <- melt(summary, id.vars = c("cohort","state","reference","n"), measure.vars = classes,
            variable.name = "subtype", value.name = "median", variable.factor = FALSE)
  wide <- dcast(r, cohort + reference + subtype ~ state, value.var = c("median", "n"))
  wide[, difference := get(paste0("median_", treated)) - median_Reference]
  wide
}
alb_contrasts <- contrast(alb_group, "Tumour")
den_contrasts <- contrast(den_group, "DEN-exposed")
for (name in c("alb_scores", "alb_pair", "alb_contrasts", "den_scores", "den_panel", "den_contrasts")) {
  fwrite(get(name), file.path(dest, paste0(name, ".csv")))
}
print(alb_contrasts)
print(den_contrasts)
