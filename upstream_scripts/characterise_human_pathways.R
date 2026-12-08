#!/usr/bin/env Rscript
## Which pathway defines human iCluster 1? The best mouse match for iC1 is Ctnnb1 + Cdkn2a + Pten,
## so the two candidate explanations for that match are a CDKN2A-loss class or a PI3K/AKT class.
## Both are testable in TCGA LIHC from mutations and copy number, with no gene-pair panel involved.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(script))
atlas <- dirname(dirname(here))
project <- normalizePath(file.path(atlas, "../../../../.."))
out <- file.path(here, "genotype_validation")
study <- "lihc_tcga_pan_can_atlas_2018"
archive <- file.path(project, paste0(study, ".tar.gz"))
member <- function(name) paste("tar -xOzf", shQuote(archive), shQuote(file.path(study, name)))
tcga <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "LIHC")))
labels <- tcga[, .(patient, class = get("iCluster clusters (k=3, Ronglai Shen)"))][class %chin% paste0("iCluster:", 1:3)]
labels[, class := sub("iCluster:", "iC", class, fixed = TRUE)]

PI3K <- c("PTEN", "PIK3CA", "PIK3R1", "AKT1", "AKT2", "MTOR", "TSC1", "TSC2", "STK11", "RICTOR")
WNT <- c("CTNNB1", "AXIN1", "APC", "ZNRF3", "RNF43")
genes <- unique(c("CDKN2A", "CDKN2B", "RB1", "TP53", PI3K, WNT))
silent <- c("Silent", "3'UTR", "5'UTR", "Intron", "RNA", "5'Flank", "3'Flank", "IGR")
mut <- fread(cmd = paste(member("data_mutations.txt"), "| awk",
                         shQuote(sprintf('NR==1 || /^(%s)\t/', paste(genes, collapse = "|")))),
             select = c("Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"))
setnames(mut, c("gene", "sample", "type"))
mut <- mut[!type %chin% silent][, patient := substr(sample, 1L, 12L)]

## discrete copy number: -2 is a deep deletion, +2 an amplification
header <- strsplit(system(paste(member("data_cna.txt"), "| head -1"), intern = TRUE), "\t", fixed = TRUE)[[1L]]
rows <- system(paste(member("data_cna.txt"), "| awk -F'\\t'",
                     shQuote(sprintf('$1 ~ /^(%s)$/', paste(genes, collapse = "|")))), intern = TRUE)
cna <- rbindlist(lapply(rows, function(r) {
  v <- strsplit(r, "\t", fixed = TRUE)[[1L]]
  data.table(gene = v[1L], patient = substr(header[-(1:2)], 1L, 12L),
             value = suppressWarnings(as.numeric(v[-(1:2)])))
}))[!is.na(value)]

altered <- function(gene_set, deletion = TRUE) {
  m <- unique(mut[gene %chin% gene_set, patient])
  c_ <- if (deletion) unique(cna[gene %chin% gene_set & value <= -2, patient]) else
    unique(cna[gene %chin% gene_set & value >= 2, patient])
  union(m, c_)
}
sets <- list(`CDKN2A (mutation or deep deletion)` = altered("CDKN2A"),
             `CDKN2A or CDKN2B or RB1` = altered(c("CDKN2A", "CDKN2B", "RB1")),
             `TP53 (mutation or deep deletion)` = altered("TP53"),
             `PI3K / AKT / mTOR pathway` = altered(PI3K),
             `PTEN alone` = altered("PTEN"),
             `Wnt pathway (CTNNB1, AXIN1, APC, ZNRF3, RNF43)` = altered(WNT))
report <- rbindlist(lapply(names(sets), function(nm) {
  d <- copy(labels)[, hit := patient %chin% sets[[nm]]]
  w <- dcast(d[, .N, by = .(class, hit)], class ~ hit, value.var = "N", fill = 0L)
  if (!"TRUE" %in% names(w)) w[, `TRUE` := 0L]
  tab <- as.matrix(w[, .(get("TRUE"), get("FALSE"))])
  data.table(alteration = nm, iC1 = sprintf("%d/%d", w[["TRUE"]][1], sum(tab[1, ])),
             iC2 = sprintf("%d/%d", w[["TRUE"]][2], sum(tab[2, ])),
             iC3 = sprintf("%d/%d", w[["TRUE"]][3], sum(tab[3, ])),
             iC1_pct = round(100 * w[["TRUE"]][1] / sum(tab[1, ])),
             iC2_pct = round(100 * w[["TRUE"]][2] / sum(tab[2, ])),
             iC3_pct = round(100 * w[["TRUE"]][3] / sum(tab[3, ])),
             fisher_p = if (sum(tab[, 1]) > 0L) fisher.test(tab)$p.value else NA_real_)
}))
setorder(report, fisher_p)
fwrite(report, file.path(out, "human_iC1_pathway_frequencies.csv"))
cat("--- pathway alteration frequency by iCluster (TCGA LIHC, mutation + discrete copy number) ---\n")
print(report[, .(alteration, iC1, iC2, iC3, pct = sprintf("%d / %d / %d", iC1_pct, iC2_pct, iC3_pct),
                 p = signif(fisher_p, 3))])
cat("\nDONE\n")
