#!/usr/bin/env Rscript
## Human driver and pathway frequencies by subtype (Figs. 4a and 5c; SD3, 3b, 3c and 10e).
## Run after run_human_calibration.R and before run_v8_review_revision.R. Writes only to the supplementary tables.
##
## A patient counts in a denominator only if they have the data needed to find that alteration: mutation data,
## or both mutation and copy-number data when the definition includes copy number. Earlier tables divided the
## HCC and BRCA counts by every patient with a subtype label, including patients without mutation data.
## The number of altered patients has not changed, except in PAAD (below). The script checks this against the
## earlier table.
##
## The PAAD and CRC patients come from SD1g. PAAD uses the 69 high-purity ductal adenocarcinomas. KRAS mutations can
## be missed in low-purity tumours: with all 142 ductal cases, the KRAS frequency in Basal-like tumours falls from
## 93% to 71%. The earlier table also included seven high-purity tumours with other histologies.
##
## Finally, it adds two columns to SD1g: mutation_data and in_driver_frequencies. A patient counts in Fig. 4a only if
## they have both the required label and mutation data. In CRC, 359 tumours have the label and 339 are counted.
##
## Part 1 reads the sources and writes one row per patient (SD3c). It needs the local TCGA files and, for BRCA
## and PAAD, the public cBioPortal API. Part 2 calculates every frequency from SD3c. To run only part 2:
##   Rscript run_human_driver_frequencies.R --from-patient-table
## Environment variable: PANCANCER_SD_DIR (folder of tables to update).
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)

base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
sd_dir   <- Sys.getenv("PANCANCER_SD_DIR", file.path(nc_dir, "supplementary_data"))
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
human    <- file.path(exp_dir, "human")
wr <- function(x, f) {                                # the same rounding as run_v8_review_revision.R
  x <- copy(x); num <- names(x)[vapply(x, is.double, logical(1))]
  for (k in num) set(x, j = k, value = { v <- x[[k]]; s <- abs(v) >= 1e-3 | v == 0 | is.na(v); w <- signif(v, 6); w[s] <- round(v[s], 6); w[!is.na(v) & abs(v) < 1e-9] <- 0; w })
  fwrite(x, file.path(sd_dir, f))
}
pat <- function(x) substr(x, 1L, 12L)

## ---- definitions ----------------------------------------------------------------------------------------
PI3K <- c("PTEN", "PIK3CA", "PIK3R1", "AKT1", "AKT2", "MTOR", "TSC1", "TSC2", "STK11", "RICTOR")
WNT  <- c("CTNNB1", "AXIN1", "APC", "ZNRF3", "RNF43")
SILENT <- c("Silent", "3'UTR", "5'UTR", "Intron", "RNA", "5'Flank", "3'Flank", "IGR")
## Events recorded for each patient: mutation, deep_deletion (-2), single_copy_loss (-1), low_level_gain (+1),
## amplification (+2) and fusion. "narrow" and "alt" list the events that count under each definition.
MUT <- "mutation"; MD <- c("mutation", "deep_deletion")
def <- function(cancer, gene, narrow = MUT, alt = narrow, source_gene = gene)
  data.table(cancer, gene, source_gene, narrow = list(narrow), alt = list(alt))
DEF <- rbind(
  rbindlist(lapply(c("CTNNB1", "TP53", "AXIN1", "PTEN", "CDKN2A", "ARID1A"), function(g) def("HCC", g))),
  rbindlist(lapply(c("TP53", "PIK3CA", "GATA3", "MAP3K1", "CDH1", "PTEN", "RB1", "ERBB2"), function(g) def("BRCA", g))),
  rbindlist(lapply(c("KRAS", "TP53", "CDKN2A", "SMAD4", "RNF43", "ARID1A"), function(g) def("PAAD", g))),
  rbindlist(lapply(c("EGFR", "KRAS", "TP53"), function(g) def("LUAD", g))),
  rbindlist(lapply(c("STK11", "KEAP1"), function(g) def("LUAD", g, MUT, MD))),
  rbindlist(lapply(c("NF1", "BRAF"), function(g) def("LUAD", g))),
  rbindlist(lapply(c("RB1", "CDKN2A"), function(g) def("LUAD", g, MUT, MD))),
  def("PRAD", "ERG_fusion", "fusion", source_gene = "ERG"), def("PRAD", "SPOP"), def("PRAD", "FOXA1"),
  def("PRAD", "PTEN_loss", MD, c(MD, "single_copy_loss"), "PTEN"), def("PRAD", "TP53", MUT, MD),
  def("PRAD", "RB1_loss", MD, c(MD, "single_copy_loss"), "RB1"),
  def("PRAD", "MYC_gain", "amplification", c("amplification", "low_level_gain"), "MYC"),
  rbindlist(lapply(c("APC", "KRAS", "TP53", "BRAF", "PIK3CA", "SMAD4", "FBXW7"), function(g) def("CRC", g))))
COPY <- c("deep_deletion", "single_copy_loss", "low_level_gain", "amplification")
SOURCE <- c(HCC = "TCGA-LIHC PanCancer Atlas (cBioPortal study file)", BRCA = "TCGA-BRCA PanCancer Atlas (cBioPortal API)",
            PAAD = "TCGA-PAAD PanCancer Atlas (cBioPortal API); high-purity ductal adenocarcinomas", LUAD = "TCGA-LUAD 2014 (cBioPortal study file)",
            PRAD = "TCGA-PRAD 2015 (cBioPortal study file; ERG status from the published table)",
            CRC = "TCGA colorectal PanCancer Atlas mutations; CMScaller labels, FDR < 0.05")

## ---- 1 one row per patient ---------------------------------------------------------------------------------
if (!"--from-patient-table" %in% commandArgs(trailingOnly = TRUE)) {
  lab4 <- fread(file.path(human, "tcga_4cancer_subtypes.csv"))
  paad76 <- lab4[cancer == "PAAD" & subtype != "LowPurity", .(pat12, subtype = c(`1` = "Basal-like", `2` = "Classical")[subtype])]
  lab4 <- lab4[cancer %chin% c("HCC", "BRCA")]
  sd1g <- fread(file.path(sd_dir, "Supplementary_Data_1g_PAAD_CRC_PatientSets.csv"))[(eligible_for_driver_frequencies)]
  lab_paad <- sd1g[cancer == "PAAD", .(cancer, pat12 = patient, subtype = label_high_purity)]
  lab_crc  <- sd1g[cancer == "CRC", .(cancer, pat12 = patient, subtype = label_cmscaller)]
  stopifnot(nrow(lab_paad) == 69L, nrow(lab_crc) == 359L, all(lab_paad$pat12 %chin% paad76$pat12))
  lab_luad <- fread(file.path(human, "tcga_luad_published_subtypes.csv"))[
    , .(cancer = "LUAD", pat12 = pat(patient),
        subtype = c(TRU = "TRU", `prox.-inflam` = "Prox_Inflam", `prox.-prolif.` = "Prox_Prolif")[expression_subtype])][!is.na(subtype)]
  prad <- fread(file.path(human, "tcga_prad_published_subtypes.csv"))[mRNA_cluster %in% 1:3]
  lab_prad <- prad[, .(cancer = "PRAD", pat12 = pat(patient), subtype = paste0("mRNA", mRNA_cluster))]

  labels <- rbindlist(list(lab4[, .(cancer, pat12, subtype)], lab_crc, lab_paad, lab_luad, lab_prad))
  stopifnot(!anyDuplicated(labels[, .(cancer, pat12)]), !anyNA(labels$subtype))

  case_list <- function(lines) unique(pat(strsplit(sub("^case_list_ids:\\s*", "", grep("^case_list_ids:", lines, value = TRUE)), "\t")[[1L]]))
  read_study <- function(open, genes) {               # open(name) returns the lines of one file in a cBioPortal study
    m <- fread(text = grep("^#", open("data_mutations.txt"), invert = TRUE, value = TRUE), sep = "\t", quote = "",
               select = c("Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"))
    m <- m[Hugo_Symbol %chin% genes & !Variant_Classification %chin% SILENT,
           .(pat12 = pat(Tumor_Sample_Barcode), gene = Hugo_Symbol, event = "mutation")]
    cl <- open("data_cna.txt"); head_ <- strsplit(cl[1L], "\t", fixed = TRUE)[[1L]]; first <- which(startsWith(head_, "TCGA"))[1L]
    keep <- cl[sub("\t.*$", "", cl) %chin% genes]
    k <- rbindlist(lapply(strsplit(keep, "\t", fixed = TRUE), function(v)
      data.table(pat12 = pat(head_[first:length(head_)]), gene = v[1L], value = suppressWarnings(as.numeric(v[first:length(head_)])))))
    k <- k[!is.na(value) & value != 0, .(pat12, gene, event = fcase(value <= -2, "deep_deletion", value < 0, "single_copy_loss",
                                                                   value >= 2, "amplification", default = "low_level_gain"))]
    list(events = unique(rbind(m, k)), mut = case_list(open("case_lists/cases_sequenced.txt")), cna = case_list(open("case_lists/cases_cna.txt")))
  }
  from_dir <- function(study) function(f) readLines(file.path(human, study, f), warn = FALSE)
  from_tar <- function(study) function(f) {
    con <- pipe(paste("tar -xOzf", shQuote(file.path(project, paste0(study, ".tar.gz"))), shQuote(file.path(study, f)))); on.exit(close(con))
    readLines(con, warn = FALSE)
  }
  api <- function(path) {
    for (i in 1:5) {
      r <- tryCatch(curl::curl_fetch_memory(paste0("https://www.cbioportal.org/api/", path),
                                            handle = curl::new_handle(timeout = 90, httpheader = "Accept: application/json")), error = identity)
      if (!inherits(r, "error") && r$status_code == 200L) return(jsonlite::fromJSON(rawToChar(r$content)))
      Sys.sleep(3)
    }
    stop("cBioPortal request failed: ", path)
  }
  read_api <- function(study, entrez) {
    seq_list <- paste0(study, "_sequenced")
    ev <- rbindlist(lapply(names(entrez), function(g) {
      x <- api(sprintf("molecular-profiles/%s_mutations/mutations?sampleListId=%s&entrezGeneId=%d&projection=SUMMARY", study, seq_list, entrez[[g]]))
      if (!length(x)) return(NULL)
      data.table(pat12 = x$patientId, gene = g, type = x$mutationType)[!type %chin% SILENT, .(pat12, gene, event = "mutation")]
    }))
    list(events = unique(ev), mut = unique(pat(api(sprintf("sample-lists/%s/sample-ids", seq_list)))), cna = NULL)
  }
  crc_json <- jsonlite::fromJSON(file.path(human, "tcga_coadread_pan_can_mutations.json"))
  src <- list(
    HCC  = read_study(from_tar("lihc_tcga_pan_can_atlas_2018"), unique(c(DEF[cancer == "HCC", source_gene], PI3K, WNT, "CDKN2B", "RB1"))),
    CRC  = list(events = unique(as.data.table(crc_json$mutations)[gene %chin% DEF[cancer == "CRC", source_gene], .(pat12 = patientId, gene, event = "mutation")]),
                mut = unique(pat(crc_json$sequenced_samples)), cna = NULL),
    BRCA = read_api("brca_tcga_pan_can_atlas_2018", c(TP53 = 7157L, PIK3CA = 5290L, GATA3 = 2625L, MAP3K1 = 4214L, CDH1 = 999L,
                                                      PTEN = 5728L, RB1 = 5925L, ERBB2 = 2064L)),
    PAAD = read_api("paad_tcga_pan_can_atlas_2018", c(KRAS = 3845L, TP53 = 7157L, CDKN2A = 1029L, SMAD4 = 4089L, RNF43 = 54894L, ARID1A = 8289L)),
    LUAD = read_study(from_dir("luad_tcga_pub"), DEF[cancer == "LUAD", source_gene]),
    PRAD = read_study(from_dir("prad_tcga_pub"), setdiff(DEF[cancer == "PRAD", source_gene], "ERG")))
  src$PRAD$events <- rbind(src$PRAD$events, prad[ERG_status == "fusion", .(pat12 = pat(patient), gene = "ERG", event = "fusion")])

  pt <- rbindlist(lapply(names(src), function(cc) {
    s <- src[[cc]]; d <- labels[cancer == cc]
    ev <- s$events[pat12 %chin% d$pat12][order(gene, event), .(events = paste(gene, event, sep = ":", collapse = ";")), by = pat12]
    d <- merge(d, ev, by = "pat12", all.x = TRUE)
    d[, .(cancer, patient = pat12, subtype, mutation_data = pat12 %chin% s$mut,
          copy_number_data = if (is.null(s$cna)) NA else pat12 %chin% s$cna, events = fifelse(is.na(events), "", events))]
  }))
  setorder(pt, cancer, subtype, patient)
  ## With the 76 earlier PAAD patients, these sources must still give the earlier counts.
  before <- fread(file.path(exp_dir, "results_v3_revised/Supplementary_Data_3_TCGA_Drivers.csv"))[cancer == "PAAD"]
  stopifnot(nrow(before) == 12L, all(paad76$pat12 %chin% src$PAAD$mut),
            before[, all(round(mut_pct * n_patients / 100) == mapply(function(s, g)
              paad76[subtype == s, sum(pat12 %chin% src$PAAD$events[gene == g, pat12])], subtype, gene))])
  wr(pt, "Supplementary_Data_3c_TCGA_PatientStatus.csv")
}

## ---- 2 frequencies, all calculated from SD3c ------------------------------------------------------------------
pt <- fread(file.path(sd_dir, "Supplementary_Data_3c_TCGA_PatientStatus.csv"))
pt[is.na(events), events := ""]
ev <- pt[events != "", .(x = unlist(strsplit(events, ";", fixed = TRUE))), by = .(cancer, patient, subtype, mutation_data, copy_number_data)]
ev[, c("gene", "event") := tstrsplit(x, ":", fixed = TRUE)]
ev[event != "fusion", ok := fifelse(event == "mutation", mutation_data, copy_number_data %in% TRUE)]
stopifnot(ev[event != "fusion", all(ok)])             # every event comes from a patient with that type of data

words <- c(mutation = "mutation", deep_deletion = "deep deletion", single_copy_loss = "single-copy loss",
           low_level_gain = "low-level gain", amplification = "amplification", fusion = "fusion")
describe <- function(e) { w <- words[e]; if (length(w) < 2L) w[[1L]] else paste(paste(w[-length(w)], collapse = ", "), "or", w[[length(w)]]) }
assessed <- function(cc, e) {
  d <- pt[cancer == cc]
  if (MUT %chin% e) d <- d[(mutation_data)]
  if (any(COPY %chin% e)) d <- d[copy_number_data %in% TRUE]
  d                                                   # fusion status was reported for every PRAD patient
}
freq <- rbindlist(lapply(seq_len(nrow(DEF)), function(i) {
  z <- DEF[i]
  one <- function(e) {
    d <- assessed(z$cancer, e); hit <- ev[cancer == z$cancer & gene == z$source_gene & event %chin% e, unique(patient)]
    d[, .(n = .N, k = sum(patient %chin% hit)), by = subtype]
  }
  a <- one(z$alt[[1L]]); b <- one(z$narrow[[1L]])
  merge(a, b, by = "subtype", suffixes = c("_alt", "_narrow"))[
    , .(cancer = z$cancer, subtype, n_patients = n_alt, gene = z$gene, n_altered = k_alt, alt_pct = 100 * k_alt / n_alt,
        alt_definition = describe(z$alt[[1L]]), n_patients_narrow = n_narrow, n_altered_narrow = k_narrow,
        narrow_pct = 100 * k_narrow / n_narrow, narrow_definition = describe(z$narrow[[1L]]))]
}))
cov <- pt[, .(labelled_patients = .N, with_mutation_data = sum(mutation_data), with_copy_number_data = sum(copy_number_data),
              with_both = sum(mutation_data & copy_number_data)), by = .(cancer, subtype)]
cov[, data_source := SOURCE[cancer]]

## Outside PAAD, the number of altered patients must match the earlier table; only the denominators may differ.
old <- fread(file.path(exp_dir, "results_v3_revised/Supplementary_Data_3_TCGA_Drivers.csv"))
setnames(old, "n_patients", "old_n")
chk <- merge(freq, old, by = c("cancer", "subtype", "gene"), all = TRUE, suffixes = c("", "_old"))
stopifnot(nrow(chk) == 146L, nrow(freq) == 146L, !anyNA(chk$old_n), !anyNA(chk$n_altered),
          chk[cancer != "PAAD", all(n_altered == round(alt_pct_old * old_n / 100))],
          chk[cancer != "PAAD", all(n_altered_narrow == round(mut_pct * old_n / 100))],
          chk[cancer == "PAAD", all(n_altered <= round(alt_pct_old * old_n / 100))],
          chk[cancer == "PAAD", identical(sort(unique(n_patients)), c(28L, 41L))])
cat("Denominators that changed (earlier -> now):\n")
print(unique(chk[n_patients != old_n, .(cancer, subtype, old_n, n_patients)]))
cat(sprintf("Largest change: %.2f percentage points\n", chk[, max(abs(alt_pct - alt_pct_old))]))
stopifnot(chk[n_patients != old_n, all(cancer %chin% c("HCC", "BRCA", "PAAD"))])
ord <- unique(old[, .(cancer, subtype, gene)])
wr(freq[ord, on = .(cancer, subtype, gene)], "Supplementary_Data_3_TCGA_Drivers.csv")
wr(cov, "Supplementary_Data_3b_TCGA_DataCoverage.csv")
print(cov[, -"data_source"])

## HCC pathways (Fig. 5c): mutation or deep deletion, in patients with both types of data
sets <- list(`Wnt pathway (CTNNB1, AXIN1, APC, ZNRF3, RNF43)` = WNT, `PTEN alone` = "PTEN", `PI3K / AKT / mTOR pathway` = PI3K,
             `TP53 (mutation or deep deletion)` = "TP53", `CDKN2A or CDKN2B or RB1` = c("CDKN2A", "CDKN2B", "RB1"),
             `CDKN2A (mutation or deep deletion)` = "CDKN2A")
cls <- c("iC1", "iC2", "iC3")
tally <- function(genes, e) {
  hit <- ev[cancer == "HCC" & gene %chin% genes & event %chin% e, unique(patient)]
  assessed("HCC", e)[, .(k = sum(patient %chin% hit), n = .N), by = subtype][match(cls, subtype)]
}
path <- rbindlist(lapply(names(sets), function(nm) {
  t3 <- tally(sets[[nm]], MD); m <- tally(sets[[nm]], MUT); d <- tally(sets[[nm]], "deep_deletion")
  f <- function(x) sprintf("%d/%d", x$k, x$n); p <- floor(100 * t3$k / t3$n + 0.5 + 1e-9)
  data.table(alteration = nm, iC1 = f(t3)[1], iC2 = f(t3)[2], iC3 = f(t3)[3], iC1_pct = p[1], iC2_pct = p[2], iC3_pct = p[3],
             fisher_p = fisher.test(cbind(t3$k, t3$n - t3$k))$p.value,
             mutation_iC1 = f(m)[1], mutation_iC2 = f(m)[2], mutation_iC3 = f(m)[3],
             deep_deletion_iC1 = f(d)[1], deep_deletion_iC2 = f(d)[2], deep_deletion_iC3 = f(d)[3])
}))
setorder(path, fisher_p)
wr(path, "Supplementary_Data_10e_Human_iCluster_PathwayFrequencies.csv")
print(path)
ct <- freq[cancer == "HCC" & gene == "CTNNB1"][match(cls, subtype)]
pair <- ct[2:3, fisher.test(cbind(n_altered, n_patients - n_altered))$p.value]
cat(sprintf("CTNNB1 mutation: %s; iC2 versus iC3, two-sided Fisher P = %.3f\n",
            ct[, paste(sprintf("%s %d/%d (%.1f%%)", subtype, n_altered, n_patients, alt_pct), collapse = ", ")], pair))

## SD1g: which labelled patients are counted in Fig. 4a
g <- fread(file.path(sd_dir, "Supplementary_Data_1g_PAAD_CRC_PatientSets.csv"))
s <- pt[cancer %chin% c("PAAD", "CRC")]
g[, mutation_data := s$mutation_data[match(paste(cancer, patient), paste(s$cancer, s$patient))]]
g[, in_driver_frequencies := eligible_for_driver_frequencies & mutation_data %in% TRUE]
stopifnot(g[(eligible_for_driver_frequencies), !anyNA(mutation_data)], g[!(eligible_for_driver_frequencies), all(is.na(mutation_data))],
          g[, sum(in_driver_frequencies), by = cancer][match(c("PAAD", "CRC"), cancer), V1] == c(69L, 339L))
front <- c("cancer", "patient", "tumour_sample", "classifier_split", "label_status", "in_fig1c", "eligible_for_driver_frequencies",
           "mutation_data", "in_driver_frequencies", "in_expression_programmes")
setcolorder(g, c(front, setdiff(names(g), front)))
wr(g, "Supplementary_Data_1g_PAAD_CRC_PatientSets.csv")
print(g[, .(listed = .N, eligible = sum(eligible_for_driver_frequencies), counted_in_fig4a = sum(in_driver_frequencies)), by = cancer])
