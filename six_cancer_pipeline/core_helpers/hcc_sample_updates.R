## HCC sample updates used by apply_hcc_updates.R, run_genotype_analysis.R and run_v8_review_revision.R.
## Source files are not changed. Every update is keyed by sample.

## 2 GSE273806 "Ctnnb1_MYC_p53" contains two genotypes that GEO lists as separate groups:
##   DP19-DP25 (GSM8437264-70)  "Bcatex3 HET, R26myc HOM, p53fl HET; AAV-Cre low dose"
##   DP26-DP32 (GSM8437271-77)  "Bcatex3 HET, R26myc HOM, p53fl HOM; AAV-Cre low dose"
P53FL_SPLIT <- c(setNames(rep("Ctnnb1_MYC_p53flHET", 7L), paste0("DP", 19:25)),
                 setNames(rep("Ctnnb1_MYC_p53flHOM", 7L), paste0("DP", 26:32)))
P53FL_MERGED <- "Ctnnb1_MYC_p53"
## HCC_P53FL=merged restores the earlier single label, for checking against older tables
split_p53fl <- !identical(Sys.getenv("HCC_P53FL"), "merged")

relabel_p53fl <- function(x) {
  x <- data.table::copy(x)
  i <- which(x$sample %in% names(P53FL_SPLIT))
  stopifnot(length(i) == 14L, all(x$model[i] %in% c(P53FL_MERGED, P53FL_SPLIT)))
  data.table::set(x, i, "model", if (split_p53fl) unname(P53FL_SPLIT[x$sample[i]]) else P53FL_MERGED)
  x[]
}
is_p53fl_group <- function(x) x$cohort == "GSE273806" & x$model %in% c(P53FL_MERGED, P53FL_SPLIT)

## 3 GSE273806 genotype group, AAV-Cre dose and sex, from the GEO family file
read_gse273806_design <- function(geo_dir) {
  l <- readLines(file.path(geo_dir, "GSE273806.txt.gz"), warn = FALSE)
  id <- cumsum(startsWith(l, "^SAMPLE"))
  pick <- function(prefix) { k <- startsWith(l, prefix); data.table::data.table(id = id[k], v = substring(l[k], nchar(prefix) + 1L)) }
  x <- pick("^SAMPLE = "); data.table::setnames(x, "v", "GSM")
  for (f in list(c("title", "!Sample_title = "), c("geo_group", "!Sample_characteristics_ch1 = group: "),
                 c("sex", "!Sample_characteristics_ch1 = Sex: "))) {
    y <- pick(f[2]); stopifnot(!anyDuplicated(y$id)); data.table::setnames(y, "v", f[1]); x <- merge(x, y, by = "id", all.x = TRUE)
  }
  x[, sample := sub("^.*(DP[0-9]+)\\s*$", "\\1", title)]
  x[, aav_cre_dose := data.table::fcase(grepl("AAV-Cre ultra low dose", geo_group, fixed = TRUE), "Ultra-low",
                                        grepl("AAV-Cre low dose", geo_group, fixed = TRUE), "Low",
                                        default = "Not applicable")]
  stopifnot(nrow(x) > 100L, !anyDuplicated(x$sample))
  x[, .(sample, GSM, geo_group, aav_cre_dose, sex)]
}

## 4 Same-study non-tumour livers that are in the count matrix but not in the shared sample sheet.
## They were processed with the tumours from the same studies. IDs, titles and tissue come from the GEO records.
## The high-dose GSE276089 livers carry activated oncogenes in many hepatocytes, so they are used only in a
## sensitivity analysis. The paired GSE215098 livers are in the sample sheet (type P) and are not listed here.
EXTRA_LIVERS <- data.table::rbindlist(list(
  data.table::data.table(cohort = "GSE242953", liver_group = "Untreated healthy liver", sample = c("HD901", "HD902", "HD903", "HD1146", "HD1147"),
                         GSM = paste0("GSM", 7776000:7776004), geo_title = sprintf("Liver, Non treated,%02d", 1:5)),
  data.table::data.table(cohort = "GSE215753", liver_group = "Untreated healthy liver", sample = paste0("HL_", 1:3),
                         GSM = paste0("GSM", 6638211:6638213), geo_title = paste0("HL_", 1:3)),
  data.table::data.table(cohort = "GSE276089", liver_group = "Non-tumour liver, same AAV-Cre dose", sample = paste0("GSM", 8490775:8490777),
                         GSM = paste0("GSM", 8490775:8490777), geo_title = sprintf("Mouse Liver Ctnnb1-tmtMmt, MYC, Control %02d", 1:3)),
  data.table::data.table(cohort = "GSE276089", liver_group = "Non-tumour liver, high AAV-Cre dose", sample = paste0("GSM", 8490778:8490780),
                         GSM = paste0("GSM", 8490778:8490780), geo_title = sprintf("Mouse Liver Ctnnb1-tmtMmt, MYC, Control High AAV %02d", 1:3)),
  data.table::data.table(cohort = "GSE67790", liver_group = "Untreated wild-type liver, 8.5 months", sample = paste0("WT_BR", 1:3),
                         GSM = paste0("GSM", 1656142:1656144), geo_title = paste0("WT RNAseq_replicate ", 1:3)),
  data.table::data.table(cohort = "GSE205130", liver_group = "FVB/N liver", sample = paste0("GSM", 6205563:6205564),
                         GSM = paste0("GSM", 6205563:6205564), geo_title = sprintf("FVB/N mouse, liver tissue, rep%d", 1:2))))
ADDED_LIVER_STUDIES <- c("GSE205130", "GSE215098", "GSE215753", "GSE242953", "GSE276089", "GSE67790")

## 5 Supplementary Data 6c. Eighteen groups have a reference in the original compilation. The other seven are added
## by run_v8_review_revision.R. Ranks among the 18 groups are written as rank18_*. This function returns the 18-group
## table with its original column names, so that the scripts can be run again.
SD6C_RANK18 <- c(rank_by_tumour_score = "rank18_tumour_score", rank_by_same_study_delta = "rank18_compiled_gain",
                 rank_by_matched_delta = "rank18_matched_gain", rank_only_GSE130668_replaced = "rank18_only_GSE130668_replaced")
compiled_groups <- function(x) {
  x <- data.table::copy(x)
  if (!"has_compiled_reference" %in% names(x)) return(x)
  x <- x[x$has_compiled_reference == TRUE]
  have <- SD6C_RANK18 %in% names(x)
  data.table::setnames(x, unname(SD6C_RANK18[have]), names(SD6C_RANK18)[have])
  x[, setdiff(names(x), c("has_compiled_reference", grep("^rank25_", names(x), value = TRUE))), with = FALSE]
}
