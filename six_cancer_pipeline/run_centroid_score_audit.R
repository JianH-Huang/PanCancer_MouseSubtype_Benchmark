#!/usr/bin/env Rscript
# Compare two readouts of the SAME fitted centroids on the original human holdouts.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pipeline <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
release <- normalizePath(file.path(pipeline, "../../.."))
base <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(release, "../..")))
project <- normalizePath(file.path(base, "../../../../.."))
pilot <- file.path(base, "../pancancer_mouse_subtype_pilot_2026-11-24")
map <- file.path(project,"result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
inputs <- file.path(base, "inputs")
sd <- file.path(release,"supplementary_data")
source(file.path(pipeline,"core_helpers/read_expression.R"))
source(file.path(pipeline,"core_helpers/fit_gene_order.R"))
source(file.path(pipeline,"core_helpers/gene_order_scores.R"))
old <- fread(file.path(sd,"Supplementary_Data_9_Classifier_Validation.csv"))
human_matrices <- function(cc) {
  if (cc %in% c("LUAD","PRAD")) {
    d <- readRDS(file.path(base,"expansion_6cancer_2026-11-29/results/luad_prad_expression_bundle.rds"))[[cc]]
    g <- intersect(rownames(d$human),rownames(d$mouse))
    tr <- d$human_meta[split=="train"]; te <- d$human_meta[split=="holdout"]
    return(list(tr=rank_expression(d$human[g,tr$sample,drop=FALSE]), train_class=tr$class,
                te=rank_expression(d$human[g,te$sample,drop=FALSE]), ref=te$class))
  }
  d <- switch(cc, HCC=load_hcc(project,map), CRC=load_crc(project,pilot,map),
              BRCA=load_brca(project,map,inputs), PAAD=load_paad(project,map,inputs))
  list(tr=do.call(cbind,lapply(d$train,function(x)rank_expression(x$expression))),
       train_class=unlist(lapply(d$train,function(x)as.character(x$meta$class)),use.names=FALSE),
       te=rank_expression(d$holdout),ref=d$heldout_labels$class)
}
evaluate <- function(cc) {
  x <- human_matrices(cc)
  stopifnot(!anyDuplicated(colnames(x$te)), !any(colnames(x$te) %in% colnames(x$tr)), identical(rownames(x$tr),rownames(x$te)))
  p <- fread(file.path(pipeline,"../locked_panels",paste0(cc,"_learned_gene_pairs.csv")))
  cls <- sort(unique(c(p$class_a,p$class_b)))
  votes0 <- votes(x$te,p,cls)
  refs <- x$ref; ids <- colnames(x$te)
  result <- list()
  for (method in c("All orthologues","Panel genes")) {
    genes <- if (method=="Panel genes") unique(c(p$gene_a,p$gene_b)) else rownames(x$te)
    tr <- x$tr[genes,,drop=FALSE]
    centres <- sapply(cls,function(cl)rowMeans(tr[,x$train_class==cl,drop=FALSE]))
    r <- cor(x$te[genes,,drop=FALSE],centres)
    margin <- r
    for (cl in cls) margin[,cl] <- r[,cl] - apply(r[,cls!=cl,drop=FALSE],1,max)
    pred <- function(v) cls[max.col(v,ties.method="first")]
    stopifnot(identical(pred(r),pred(margin)))
    result[[method]] <- rbindlist(lapply(cls,function(cl) data.table(cancer=cc,sample=ids,reference=refs,
       subtype=cl,genes=length(genes),centroid=method,raw_correlation=r[,cl],competitor_margin=margin[,cl],
       centroid_call=pred(r),panel_vote=votes0[,cl],panel_call=predict_votes(votes0))))
  }
  z <- rbindlist(result)
  metrics <- z[,.(n_patients=.N,n_in_subtype=sum(reference==subtype),n_genes=first(genes),
     raw_auc=class_auc(raw_correlation,reference==subtype),margin_auc=class_auc(competitor_margin,reference==subtype),
     vote_auc=class_auc(panel_vote,reference==subtype),centroid_correct=sum(centroid_call==reference),
     panel_correct=sum(panel_call==reference)),by=.(cancer,centroid,subtype)]
  z0 <- old[cancer==cc]
  stopifnot(nrow(z0)==1, length(ids)==z0$n_holdout)
  for (m in unique(metrics$centroid)) {
    row <- metrics[centroid==m]
    prefix <- if (m=="All orthologues") "all_orth_centroid_" else "panel_centroid_"
    stopifnot(abs(median(row$raw_auc)-z0[[paste0(prefix,"auc")]])<.000051,
              abs(100*row$centroid_correct[1]/length(ids)-z0[[paste0(prefix,"acc")]])<.0051,
              abs(median(row$vote_auc)-z0$gene_order_auc)<.000051)
  }
  cat(cc,"verified",length(ids),"held-out samples\n")
  list(scores=z,metrics=metrics)
}
all <- lapply(old$cancer,evaluate)
fwrite(rbindlist(lapply(all,`[[`,"metrics")),file.path(sd,"Supplementary_Data_9e_Centroid_Score_Definitions.csv"))
fwrite(rbindlist(lapply(all,`[[`,"scores")),file.path(sd,"Supplementary_Data_9f_Heldout_Centroid_Scores.csv"))
