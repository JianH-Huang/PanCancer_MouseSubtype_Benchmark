#!/usr/bin/env Rscript
## Expression programmes in patients and matched mouse groups (Fig. 7a,b; SD4, 4b, 4c, 4d and 4e).
## Run after run_human_driver_frequencies.R and before run_v8_review_revision.R. Writes only to the supplementary tables.
##
## Why this script replaces part of run_v3_comprehensive_revision.R: the earlier "length-normalised" analysis
## divided the mouse counts by gene length but left the patient data unchanged. No patient matrix is normalised for
## gene length. The HCC matrix holds STAR counts, the CRC matrix holds unscaled counts, and the other four hold RSEM
## values scaled by the upper quartile. The earlier analysis therefore compared length-normalised mouse values with
## patient values that were not. Here both species are treated in the same way.
##
## Versions (SD4e gives the results of each):
##   As deposited             Patients: counts. Mice: deposited values (counts, or FPKM/RPKM in three cohorts).
##                            The "orig" columns use this version, and it has not changed.
##   Counts in both species   The FPKM/RPKM cohorts are multiplied by mouse gene length.
##   Length-normalised        Main analysis ("tpm" columns). Each species uses its own median spliced transcript length:
##                            Ensembl 113 for human, GENCODE VM25 for mouse. FPKM/RPKM cohorts are left unchanged.
##   Coding transcripts       As above, with lengths from protein-coding transcripts only.
##   Mouse lengths in both    Both species use the mouse lengths. This shows how much the result depends on
##                            differences between the two annotations.
## Scores are within-sample rank percentiles, so scaling a sample to a million (TPM) does not change them.
## Genes without a length in both species are left out of the length-normalised versions. No programme gene is lost.
##
## The script stops if its as-deposited scores differ from the existing SD4b.
## Environment variable: PANCANCER_SD_DIR (folder of tables to update).
suppressPackageStartupMessages({library(data.table); library(nlme); library(CMScaller)})
setDTthreads(1L)

base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
sd_dir   <- Sys.getenv("PANCANCER_SD_DIR", file.path(nc_dir, "supplementary_data"))
code_dir <- file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark")
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
pilot    <- file.path(base_dir, "../pancancer_mouse_subtype_pilot_2026-11-24")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
gtf_file <- file.path(project, "Homo_sapiens.GRCh38.113.chr.gtf.gz")
source(file.path(base_dir, "fit_gene_order.R"))
source(file.path(base_dir, "gene_order_scores.R"))
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(code_dir, "six_cancer_pipeline/core_helpers/programme_stats.R"))
rd <- function(f) fread(file.path(sd_dir, f))
EPS <- 1e-9
CANCERS <- c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")
LENGTH_NORMALISED <- c("GSE164758", "GSE84447", "GSE289099")     # deposited as FPKM or RPKM
SORTED <- "GSE84447"

## ---- 1 median spliced transcript lengths, in kb ---------------------------------------------------------------
omap <- orthologues(map_file, "external_gene_name")
tx <- fread(cmd = paste("gzip -dc", shQuote(file.path(base_dir, "inputs/wgEncodeGencodeCompVM25.txt.gz"))), select = c(2, 10, 11, 13),
            col.names = c("tx", "starts", "ends", "mouse"))
bounds <- function(s) as.numeric(strsplit(sub(",$", "", s), ",", fixed = TRUE)[[1L]])
tx[, len := mapply(function(s, e) sum(bounds(e) - bounds(s)), starts, ends)]
attrs <- fread(cmd = paste("gzip -dc", shQuote(file.path(base_dir, "inputs/wgEncodeGencodeAttrsVM25.txt.gz"))), header = FALSE,
               select = c(5, 7), col.names = c("tx", "type"))
tx[attrs, on = "tx", type := i.type]
stopifnot(!anyNA(tx$type))
to_symbol <- function(x) merge(x, omap[, .(mouse, symbol)], by = "mouse")[, .(len = median(len)), by = symbol]
mouse_all    <- to_symbol(tx[, .(len = median(len)), by = mouse])
mouse_coding <- to_symbol(tx[type == "protein_coding", .(len = median(len)), by = mouse])

ex <- fread(cmd = paste("gzip -dc", shQuote(gtf_file), "| awk -F'\\t' '$3==\"exon\"{print $4\"\\t\"$5\"\\t\"$9}'"),
            header = FALSE, sep = "\t", quote = "", col.names = c("s", "e", "a"))
field <- function(k) sub(sprintf('.*%s "([^"]+)".*', k), "\\1", ex$a)
ex[, `:=`(human_id = field("gene_id"), tx = field("transcript_id"), type = field("transcript_biotype"), a = NULL)]
hx <- ex[, .(len = sum(e - s + 1)), by = .(human_id, tx, type)]
by_id <- function(x) merge(x[, .(len = median(len)), by = human_id], omap[, .(human_id, symbol)], by = "human_id")[, .(symbol, len)]
human_all <- by_id(hx); human_coding <- by_id(hx[type == "protein_coding"])
stopifnot(!anyDuplicated(human_all$symbol), !anyDuplicated(mouse_all$symbol), nrow(human_all) > 12000L, nrow(human_coding) > 12000L)
kb <- function(tab, genes) tab$len[match(genes, tab$symbol)] / 1000

## ---- 2 programmes -----------------------------------------------------------------------------------------------
sigs <- list(
  CD8_Cytotoxic      = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "NKG7", "IFNG", "TBX21", "EOMES", "CXCR3", "CD3D", "CD3E"),
  IFNg_AntigenPres   = c("STAT1", "IRF1", "CXCL9", "CXCL10", "IDO1", "GBP1", "TAP1", "TAP2", "B2M", "PSMB8", "PSMB9", "CIITA"),
  Macrophage_Myeloid = c("CD68", "CSF1R", "CD163", "MRC1", "ITGAM", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCGR3A", "MARCO"),
  CAF_TGFb_Stroma    = c("FAP", "COL1A1", "COL1A2", "COL3A1", "POSTN", "FN1", "ACTA2", "PDGFRB", "TGFB1", "LOX", "MMP2", "TAGLN"),
  CellCycle_Prolif   = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "BIRC5", "AURKA", "AURKB", "PCNA", "MCM2", "UBE2C", "NUSAP1"),
  Housekeeping_Ctrl  = c("ACTB", "GAPDH", "HPRT1", "RPL13A", "RPLP0", "TBP", "YWHAZ", "PPIA", "PGK1", "SDHA", "UBC", "EEF1A1"),
  Ribosomal_Ctrl     = c("RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPS2", "RPS3", "RPS4X", "RPS6", "RPS8", "RPS18"),
  OXPHOS_Ctrl        = c("NDUFA1", "NDUFB1", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC1", "CYC1", "CS"))
BIOLOGICAL <- names(sigs)[1:5]
panel_genes <- unique(unlist(lapply(CANCERS, function(cc) { p <- fread(file.path(code_dir, "locked_panels", paste0(cc, "_learned_gene_pairs.csv"))); c(p$gene_a, p$gene_b) })))
sigs$CellCycle_NoOverlap <- setdiff(sigs$CellCycle_Prolif, panel_genes)

## ---- 3 expression data: the patients used by the classifiers (CRC: only the 63 TCGA training tumours) -------------------
lp_bundle <- readRDS(file.path(exp_dir, "results/luad_prad_expression_bundle.rds"))
load_bundle <- function(cc) {
  if (cc %chin% c("LUAD", "PRAD")) {
    d <- lp_bundle[[cc]]
    return(list(h = d$human, hm = d$human_meta[, .(sample, subtype = class)], m = d$mouse, mm = d$mouse_meta))
  }
  d <- switch(cc, HCC = load_hcc(project, map_file), CRC = load_crc(project, pilot, map_file),
              BRCA = load_brca(project, map_file, file.path(base_dir, "inputs")), PAAD = load_paad(project, map_file, file.path(base_dir, "inputs")))
  tr <- d$train[[1L]]
  if (cc == "CRC") return(list(h = tr$expression, hm = tr$meta[, .(sample, subtype = class)], m = d$mouse, mm = d$mouse_meta))
  list(h = cbind(tr$expression, d$holdout), hm = rbind(tr$meta[, .(sample, subtype = class)], d$heldout_labels[, .(sample, subtype = class)]),
       m = d$mouse, mm = d$mouse_meta)
}
to_linear <- function(h, cc) {                        # undo the log, so that values can be divided by gene length
  x <- if (cc == "HCC") 2^h - 1 else if (max(h) < 50) 2^h - 0.1 else h
  x[abs(x) < 1e-6] <- 0
  stopifnot(min(x) >= 0)
  x
}

## ---- 4 scores -----------------------------------------------------------------------------------------------------
MAIN <- "Length-normalised"
VERSIONS <- c("As deposited", "Counts in both species", MAIN, "Length-normalised, coding transcripts", "Length-normalised, mouse lengths in both")
two_axis <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
rows <- list(); rand_rows <- list()
set.seed(2026)                                        # the random gene sets are the same as before
for (cc in CANCERS) {
  o <- load_bundle(cc)
  genes <- intersect(intersect(rownames(o$h), rownames(o$m)), mouse_all$symbol)
  h <- o$h[genes, , drop = FALSE]; m <- o$m[genes, , drop = FALSE]; hl <- to_linear(h, cc)
  stopifnot(min(m) >= 0)
  ln <- o$mm$cohort %chin% LENGTH_NORMALISED
  divide <- function(x, len) { x[, !ln] <- x[, !ln, drop = FALSE] / len; x }                # deposited FPKM and RPKM are left unchanged
  Lm <- kb(mouse_all, genes); Lh <- kb(human_all, genes); Cm <- kb(mouse_coding, genes); Ch <- kb(human_coding, genes)
  a <- !is.na(Lh); b <- !is.na(Cm) & !is.na(Ch)
  mc <- m; mc[, ln] <- mc[, ln, drop = FALSE] * Lm
  R <- function(x) rank_expression(x)
  ranks <- setNames(list(
    list(h = R(h), m = R(m)),
    list(h = R(h), m = R(mc)),
    list(h = R(hl[a, , drop = FALSE] / Lh[a]), m = R(divide(m, Lm)[a, , drop = FALSE])),
    list(h = R(hl[b, , drop = FALSE] / Ch[b]), m = R(divide(m, Cm)[b, , drop = FALSE])),
    list(h = R(hl / Lm), m = R(divide(m, Lm)))), VERSIONS)
  cat(sprintf("%s: %d genes; %d without a human length; %d without coding lengths\n", cc, length(genes), sum(!a), sum(!b)))

  ## 100 random, 100 length-matched and 100 rank-matched gene sets, drawn as before
  h_mean <- rowMeans(ranks[[1L]]$h); cd8 <- intersect(sigs$CD8_Cytotoxic, genes); lens <- 1000 * Lm
  pick <- function(target, values) lapply(1:100, function(i) unique(vapply(target, function(v) sample(genes[order(abs(values - v))[1:80]], 1L), character(1))))
  sets <- list(unif = lapply(1:100, function(i) sample(genes, length(cd8))), len = pick(lens[match(cd8, genes)], lens), hrk = pick(h_mean[cd8], h_mean))

  for (i in which(two_axis$cancer == cc)) {
    r  <- two_axis[i]
    hi <- which(o$hm$subtype == r$subtype)
    mi <- which(o$mm$cohort == r$cohort & o$mm$model == r$model & o$mm$site == r$site & o$mm$model_type == r$model_type)
    stopifnot(length(mi) == r$samples, length(hi) > 0L)
    score <- function(g, k, v) { g <- intersect(g, rownames(ranks[[v]]$h)); median(100 * colMeans(ranks[[v]][[k]][g, if (k == "h") hi else mi, drop = FALSE])) }
    for (nm in names(sigs)) {
      g <- intersect(sigs[[nm]], genes)
      stopifnot(all(g %chin% genes[a]), all(g %chin% genes[b]))                             # every version uses the same programme genes
      for (v in VERSIONS) rows[[length(rows) + 1L]] <- data.table(
        cancer = cc, subtype = r$subtype, cohort = r$cohort, model = r$model, site = r$site, model_type = r$model_type, mouse_samples = r$samples,
        mouse_group_id = paste(cc, r$cohort, r$model, r$site, r$model_type, sep = "|"),
        cohort_already_len_norm = r$cohort %chin% LENGTH_NORMALISED, tme_program = nm, n_genes_retained = length(g),
        genes_retained = paste(g, collapse = ";"), version = v, human = score(g, "h", v), mouse = score(g, "m", v))
    }
    gap <- function(s, v) median(vapply(s, function(g) score(g, "m", v) - score(g, "h", v), numeric(1)))
    rand_rows[[length(rand_rows) + 1L]] <- data.table(cancer = cc, subtype = r$subtype,
      rand_unif_orig = gap(sets$unif, VERSIONS[1L]), rand_unif_tpm = gap(sets$unif, MAIN),
      rand_len_orig = gap(sets$len, VERSIONS[1L]), rand_len_tpm = gap(sets$len, MAIN),
      rand_hrk_orig = gap(sets$hrk, VERSIONS[1L]), rand_hrk_tpm = gap(sets$hrk, MAIN))
  }
}
long <- rbindlist(rows); long[, gap := mouse - human]
stopifnot(nrow(long) == 19L * 9L * length(VERSIONS))

## ---- 5 SD4, 4b, 4c and 4d -----------------------------------------------------------------------------------------
key <- setdiff(names(long), c("version", "human", "mouse", "gap"))
pick_version <- function(v) long[version == v, c(key, "human", "mouse", "gap"), with = FALSE]
wide <- cbind(pick_version(VERSIONS[1L])[, setnames(.SD, c("human", "mouse", "gap"), c("human_score", "mouse_score", "delta_mouse_minus_human"))],
              pick_version(MAIN)[, .(human_score_tpm = human, mouse_score_tpm = mouse, delta_tpm = gap)])
old <- rd("Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv")
chk <- merge(wide, old, by = c("cancer", "subtype", "tme_program"), suffixes = c("", ".old"))
stopifnot(nrow(chk) == 171L, nrow(old) == 171L, chk[, all(genes_retained == genes_retained.old)],
          chk[, max(abs(human_score - human_score.old), abs(mouse_score - mouse_score.old))] < 1e-6)
fwrite(wide[tme_program %chin% BIOLOGICAL], file.path(sd_dir, "Supplementary_Data_4_TME_Conservation.csv"))
fwrite(wide, file.path(sd_dir, "Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv"))
st <- programme_stats(wide)
fwrite(st, file.path(sd_dir, "Supplementary_Data_4c_TME_Sensitivity_Stats.csv"))
rnd <- rbindlist(rand_rows)
old_rnd <- rd("Supplementary_Data_4d_TME_RandomGeneControls.csv")
orig_cols <- c("rand_unif_orig", "rand_len_orig", "rand_hrk_orig")
stopifnot(identical(rnd$subtype, old_rnd$subtype), max(abs(as.matrix(rnd[, ..orig_cols]) - as.matrix(old_rnd[, ..orig_cols]))) < 1e-6)
fwrite(rnd, file.path(sd_dir, "Supplementary_Data_4d_TME_RandomGeneControls.csv"))

## ---- 6 SD4e: every version --------------------------------------------------------------------------------------------
med6 <- function(y, k) vapply(split(y, factor(k, CANCERS)), median, numeric(1))
exact <- function(y, k) wilcox.test(med6(y, k), exact = TRUE)$p.value
lme_p <- function(y, k) { d <- data.frame(y = y, k = k); tryCatch(summary(lme(y ~ 1, random = ~ 1 | k, data = d))$tTable[1L, 5L], error = function(e) NA_real_) }
sd4e <- long[, {
  z <- med6(gap, cancer); k <- cohort != SORTED; ct <- suppressWarnings(cor.test(human, mouse, method = "spearman"))
  c(list(n_pairs = .N, median_gap = median(gap), pairs_lower = sum(gap < 0), cancers_lower = sum(z < 0), wilcoxon_p = exact(gap, cancer),
         mixed_model_p = lme_p(gap, cancer), median_gap_without_sorted = median(gap[k]), cancers_lower_without_sorted = sum(med6(gap[k], cancer[k]) < 0),
         wilcoxon_p_without_sorted = exact(gap[k], cancer[k]), spearman_rho = unname(ct$estimate), spearman_p = ct$p.value),
    as.list(setNames(z, paste0("gap_", CANCERS))))
}, by = .(version, tme_program)]
sd4e[tme_program %chin% BIOLOGICAL, q_five_programmes := p.adjust(wilcoxon_p, "BH"), by = version]
sd4e[, used_in := fcase(version == VERSIONS[1L], "Fig. 7a,b (original units)", version == MAIN, "Fig. 7a (length-normalised); main analysis", default = "Sensitivity")]
setcolorder(sd4e, c("version", "used_in", "tme_program", "n_pairs", "median_gap", "pairs_lower", "cancers_lower", "wilcoxon_p", "q_five_programmes"))
num <- names(sd4e)[vapply(sd4e, is.double, logical(1))]
for (k in num) set(sd4e, j = k, value = signif(sd4e[[k]], 6))
stopifnot(nrow(sd4e) == 9L * length(VERSIONS),
          max(abs(sd4e[version == MAIN][match(st$tme_program, tme_program), median_gap] - st$median_delta_tpm)) < 0.0051,
          max(abs(sd4e[version == VERSIONS[1L]][match(st$tme_program, tme_program), median_gap] - st$median_delta_orig)) < 0.0051)
fwrite(sd4e, file.path(sd_dir, "Supplementary_Data_4e_TME_UnitSensitivity.csv"))
print(sd4e[tme_program %chin% BIOLOGICAL, .(version, tme_program, median_gap = round(median_gap, 1), cancers_lower, p = round(wilcoxon_p, 4),
                                            q = round(q_five_programmes, 3), lme = signif(mixed_model_p, 2))][order(tme_program)])
cat("Random gene sets (median of 19 pairs):\n"); print(rnd[, lapply(.SD, function(v) round(median(v), 2)), .SDcols = -(1:2)])
