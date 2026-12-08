#!/usr/bin/env Rscript
# Rebuild the release HCC inputs from the analysis manifest, canonical labels and raw counts.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
source(file.path(here, "core_helpers/read_expression.R"))
source(file.path(here, "core_helpers/gene_order_scores.R"))
release <- normalizePath(file.path(here, "../../.."))
base <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(release, "../..")))
project <- normalizePath(file.path(base, "../../../../.."))
sd <- file.path(release, "supplementary_data")
read_sd <- function(name) fread(file.path(sd, name))
own <- fread(file.path(release, "geo_inhouse/InHouse_Mouse_Analysis_Manifest.csv"))
lab <- read_hcc_labels(project)
stopifnot(!anyDuplicated(own$sample), setequal(own$sample, lab[trimws(geo_accession) == "This study", sample]),
          own[type == "Tumor", .N] == 24L, own[type == "Normal", .N] == 12L)
tum <- read_sd("Supplementary_Data_0_Master_Sample_Manifest.csv")[cancer == "HCC" & grepl("^Core", atlas_role),
                                                                   .(sample, cohort, model, site, model_type)]
stopifnot(!anyDuplicated(tum$sample), all(tum$sample %chin% lab$sample), nrow(tum) == 315L,
          setequal(tum[cohort == "This study", sample], own[type == "Tumor", sample]))
controls <- own[type == "Normal", sample]
ids <- c(tum$sample, controls)
raw <- readRDS(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))[, ids, drop=FALSE]
map <- orthologues(file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds"), "external_gene_name")
expr <- symbol_matrix(raw, rownames(raw), map, "mouse")
panels <- c(`TCGA iCluster`="HCC", Hoshida="HCC_Hoshida", `Müller HuMo`="HCC_HuMo",
            `Lee Survival`="HCC_LeeSurvival", `Woo CC-like`="HCC_WooCCLike")
groups <- list()
for (label in names(panels)) {
  panel <- fread(file.path(here, "../locked_panels", paste0(panels[label], "_learned_gene_pairs.csv")))
  classes <- sort(unique(c(panel$class_a, panel$class_b)))
  scored <- votes(expr, panel, classes)
  scored_tum <- scored[tum$sample, , drop=FALSE]
  wide <- cbind(tum, as.data.table(scored_tum), candidate=predict_votes(scored_tum))
  long <- melt(wide, measure.vars=classes, variable.name="subtype", value.name="score", variable.factor=FALSE)
  groups[[label]] <- long[, .(samples=.N, score_median=round(median(score),2), q25=round(quantile(score,.25),2),
                               q75=round(quantile(score,.75),2), first_calls=sum(candidate==subtype)),
                           by=.(cohort,model,model_type,subtype)][, taxonomy:=label]
  if (label == "TCGA iCluster") {
    dest <- file.path(here, "core_helpers/hcc_inputs")
    dir.create(dest, recursive=TRUE, showWarnings=FALSE)
    old <- read_sd("Supplementary_Data_2b_Core_SampleScores.csv")[cancer=="HCC"]
    check <- merge(long, old[, .(sample,subtype,reference=score)], by=c("sample","subtype"))
    stopifnot(nrow(check)==nrow(old), nrow(check)==nrow(long), max(abs(check$score-check$reference))<1e-6)
    ctrl <- read_sd("Supplementary_Data_6f_LiverReference_SampleScores.csv")[cohort=="This study"]
    stopifnot(setequal(ctrl$sample, controls), max(abs(as.matrix(ctrl[, ..classes])-scored[ctrl$sample,classes]))<1e-6)
    fwrite(wide, file.path(dest,"HCC_mouse_sample_scores.csv"))
    # The checked released subtype table also carries patient medians and ranks.
    atlas <- read_sd("Supplementary_Data_2_SixCancer_ModelAtlas.csv")[cancer=="HCC"]
    med <- long[, .(n=.N, m=median(score)), by=.(subtype,cohort,model,site,model_type)]
    a <- merge(med,atlas,by=c("subtype","cohort","model","site","model_type"))
    stopifnot(nrow(a)==nrow(atlas),nrow(a)==nrow(med),all(a$n==a$samples),max(abs(a$m-a$score))<1e-6)
    fwrite(atlas[, !c("human_q25","human_q75"), with=FALSE],file.path(dest,"HCC_model_by_subtype.csv"))
  }
}
rebuilt <- rbindlist(groups)
official <- read_sd("Supplementary_Data_11c_HCC_MultiTaxonomy_ModelAtlas.csv")
key <- c("taxonomy","subtype","cohort","model","model_type")
setorderv(rebuilt,key);setorderv(official,key)
stopifnot(identical(rebuilt[, ..key],official[, ..key]))
for (col in c("samples","score_median","q25","q75","first_calls")) stopifnot(max(abs(rebuilt[[col]]-official[[col]]))<1e-6)
cat("Verified", nrow(tum), "HCC tumour profiles,",length(controls),"in-house liver controls and",nrow(rebuilt),"group-by-subtype rows across five locked classifications.\n")
