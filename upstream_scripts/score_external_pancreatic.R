suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(script))
atlas <- normalizePath(file.path(here, "../../pancancer_gene_order_reanalysis"))
project <- normalizePath(file.path(atlas, "../../../../.."))
inputs <- file.path(here, "inputs")
out <- file.path(here, "results")
dir.create(out, showWarnings = FALSE)
release_reader <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "../six_cancer_pipeline/core_helpers/read_expression.R")
if (!file.exists(release_reader)) release_reader <- file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "manuscript", "nature_communications_2026-12-03_revised_36", "code/PanCancer_MouseSubtype_Benchmark/six_cancer_pipeline/core_helpers/read_expression.R")
source(release_reader)
source(file.path(atlas, "gene_order_scores.R"))
lookup <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
map_id <- orthologues(lookup, "ensembl_gene_id")
map_symbol <- orthologues(lookup, "external_gene_name")
panel <- function(cancer) fread(file.path(atlas, paste0(cancer, "_learned_gene_pairs.csv")))
write_result <- function(x, filename) fwrite(x, file.path(out, paste0(filename, ".csv")))
read_block <- function(path, begin, end, columns = NULL) {
  con <- gzfile(path); on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  a <- match(begin, lines); b <- match(end, lines)
  stopifnot(!is.na(a), !is.na(b), a < b)
  fread(text = paste(lines[(a+1L):(b-1L)], collapse = "\n"), sep = "\t", select = columns)
}
field <- function(path, key) {
  prefix <- paste0(key, ": ")
  x <- read_series_fields(path, "characteristics_ch1", c(characteristics_ch1 = prefix))[[1]]
  stopifnot(all(startsWith(x, prefix)))
  substring(x, nchar(prefix)+1L)
}
matrix_path <- function(id) file.path(inputs, paste0(id, "_series_matrix.txt.gz"))
meta_for <- function(path) {
  m <- read_series_fields(path, c("geo_accession", "title", "source_name_ch1"))
  setnames(m, "geo_accession", "sample")
  stopifnot(!anyDuplicated(m$sample))
  m
}
common_panel <- function(fixed, matrices) {
  shared <- Reduce(intersect, lapply(matrices, rownames))
  keep <- fixed[gene_a %chin% shared & gene_b %chin% shared]
  stopifnot(uniqueN(keep, by = c("class_a","class_b")) == uniqueN(fixed, by = c("class_a","class_b")))
  keep
}
score_one <- function(m, x, fixed) {
  stopifnot(!anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)), all(m$sample %chin% colnames(x)),
            all(is.finite(x)), !anyDuplicated(m$sample))
  s <- votes(x[, m$sample, drop = FALSE], fixed, sort(unique(c(fixed$class_a, fixed$class_b))))
  cbind(m, as.data.table(s), data.table(leader = unname(predict_votes(s)), pairs = nrow(fixed)))
}

run_pdac <- function() {
  ids <- c("GSE164180", "GSE271004")
  counts_paths <- file.path(inputs, c("GSE164180_Flowers_Counts.txt.gz", "GSE271004_kallisto_gene_counts_matrix.txt.gz"))
  blocks <- lapply(seq_along(ids), function(i) {
    path <- matrix_path(ids[i])
    m <- meta_for(path)
    m[, genotype := field(path, "genotype")]
    if (i == 2L) {
      m[, cell_line := field(path, "cell line")]
      m[, treatment := field(path, "treatment")]
      stopifnot(sum(m$cell_line == "No") == sum(startsWith(m$title, "Bulk_")))
      m <- m[cell_line == "No" & treatment == "None" & startsWith(title, "Bulk_KTrp53_")]
      m[, column := title]
    } else {
      stopifnot(all(m$source_name_ch1 == "Pancreatic tumor"))
      m[, column := sub("^BF[[:digit:]]+: ", "", title)]
    }
    m[, lineage := fcase(grepl("Ptf1a", genotype, ignore.case = TRUE), "Acinar",
                         grepl("Sox9", genotype, ignore.case = TRUE), "Ductal")]
    title_acinar <- grepl("Acinar cell-derived|_AC_", m$title)
    title_ductal <- grepl("Ductal cell-derived|_DU_", m$title)
    stopifnot(all(xor(title_acinar,title_ductal)), identical(title_acinar,m$lineage=="Acinar"))
    m[, cohort := ids[i]]
    stopifnot(!anyNA(m$lineage), all(grepl("Trp53", m$genotype)), !anyDuplicated(m$column),
              nrow(m) == c(7L,9L)[i])
    values <- fread(counts_paths[i])
    names_m <- m$column
    x <- as.matrix(values[, ..names_m]); colnames(x) <- m$sample
    genes <- sub("\\.[0-9]+$", "", values[[1L]])
    stopifnot(!anyDuplicated(genes), all(is.finite(x)), all(x >= 0))
    list(m=m[, .(sample, title, cohort, lineage, genotype)], x=symbol_matrix(x, genes, map_id, "mouse"))
  })
  fixed <- panel("PAAD")
  length_table <- fread(file.path(atlas, "manuscript/input_unit_audit/m25_gene_lengths.csv"))
  keep <- common_panel(fixed, lapply(blocks, `[[`, "x"))
  len <- setNames(length_table$median_spliced, length_table$symbol)
  stopifnot(all(c(keep$gene_a, keep$gene_b) %chin% names(len)))
  scores <- rbindlist(lapply(blocks, function(b) {
    x <- b$x[unique(c(keep$gene_a, keep$gene_b)), , drop=FALSE]
    length_proxy <- sweep(x, 1, len[rownames(x)], "/")
    rbind(score_one(b$m, x, keep)[, input := "Deposited counts"],
          score_one(b$m, length_proxy, keep)[, input := "Spliced-length proxy"])
  }))
  summary <- scores[, .(profiles=.N, classical_median=median(Classical),
                        classical_first=sum(leader=="Classical"), ties=sum(leader=="Tie"),
                        basal_first=sum(leader=="Basal-like")), by=.(input, cohort, lineage, pairs)]
  reference <- fread(file.path(atlas,"PAAD_human_holdout_performance.csv"))
  stopifnot(nrow(keep)==nrow(fixed))
  candidate <- melt(scores, id.vars=c("sample","input","cohort","lineage","leader"),
                    measure.vars=c("Basal-like","Classical"),variable.name="target",value.name="score",
                    variable.factor=FALSE)
  candidate[reference, on=.(target=subtype), `:=`(patient_median=i.human_median,patient_q25=i.human_q25)]
  evidence <- candidate[, .(profiles=.N,median_score=median(score),median_margin=median(2*score-100),
                            first=sum(leader==target),ties=sum(leader=="Tie"),
                            first_at_q25=sum(leader==target & score>=patient_q25-1e-9),
                            patient_median=unique(patient_median),patient_q25=unique(patient_q25)), 
                        by=.(input,cohort,lineage,target)]
  write_result(evidence,"pdac_target_evidence")
  labels <- function(x, n) combn(seq_along(x), n, function(idx) class_auc(x, seq_along(x) %in% idx))
  study <- scores[, {
    is_ac <- lineage == "Acinar"
    permutations <- labels(Classical, sum(is_ac))
    obs <- class_auc(Classical, is_ac)
    list(AUROC=obs, ac_minus_du=median(Classical[is_ac])-median(Classical[!is_ac]),
         n_acinar=sum(is_ac), n_ductal=sum(!is_ac), assignments=length(permutations),
         exact_p_two_sided=mean(abs(permutations-.5) >= abs(obs-.5)-1e-10))
  }, by=.(input, cohort)]
  combined <- scores[, {
    within <- split(.SD, cohort)
    nulls <- lapply(within, function(x) labels(x$Classical, sum(x$lineage=="Acinar")))
    null <- as.vector(outer(nulls[[1L]],nulls[[2L]], "+"))/2
    obs <- mean(vapply(within, function(x) class_auc(x$Classical, x$lineage=="Acinar"), numeric(1)))
    list(mean_study_AUROC=obs, assignments=length(null), exact_p_two_sided=mean(abs(null-.5)>=abs(obs-.5)-1e-10))
  }, by=input]
  stopifnot(all(abs(scores$Classical + scores[["Basal-like"]] - 100) < 1e-8))
  write_result(keep, "pdac_common_pairs"); write_result(scores,"pdac_profiles")
  write_result(summary, "pdac_lineage_summary"); write_result(study, "pdac_lineage_contrasts")
  write_result(combined, "pdac_stratified_test")
}

run_crc <- function() {
  path <- matrix_path("GSE50794")
  m <- meta_for(path)
  m[, `:=`(cohort="GSE50794", model=field(path, "genotype code"),
           block=field(path,"data set"), batch=field(path,"batch"))]
  m[, specimen := fcase(source_name_ch1=="primary colon cancer","Tumour",
                        source_name_ch1=="normal colon control","Normal colon")]
  stopifnot(!anyNA(m$specimen), all(m[specimen=="Normal colon",model]=="WT"), nrow(m)==60L,
            all(m[block=="Training set",batch] %in% c("1","2")), all(m[block=="Validation set",batch]=="3"))
  a <- read_block(path,"!series_matrix_table_begin","!series_matrix_table_end")
  ann <- read_block(file.path(atlas,"inputs/GPL1261.annot.gz"),"!platform_table_begin","!platform_table_end",c("ID","Gene symbol"))
  setnames(ann,c("ID","Gene symbol"),c("ID_REF","mouse"))
  stopifnot(!anyDuplicated(a$ID_REF), !anyDuplicated(ann$ID_REF), setequal(names(a)[-1],m$sample))
  ann[, symbol := map_symbol$symbol[match(mouse, map_symbol$mouse)]]
  fixed <- panel("CRC")
  annot <- ann[symbol %chin% unique(c(fixed$gene_a, fixed$gene_b))]
  a <- merge(annot[,.(ID_REF,symbol)], a, by="ID_REF")
  collapse <- function(fun) {
    z <- a[, lapply(.SD,fun), by=symbol, .SDcols=m$sample]
    ex <- as.matrix(z[, -1L]); rownames(ex) <- z$symbol; ex
  }
  series <- lapply(list(Median=median,Mean=mean),collapse)
  external <- fread(file.path(atlas,"manuscript/orthogonal_validation/crc_GSE307773_untreated_colon_scores.csv"))[model %chin% c("Apc","AK")]
  external[model=="Apc",model:="A"]
  ids <- external$column
  bulk <- fread(file.path(atlas,"inputs/GSE307773_MAPK_paper_GS_counts_batch_corrected_raw_counts.csv.gz"))
  x <- as.matrix(bulk[, ..ids]); colnames(x) <- external$sample
  e307 <- symbol_matrix(x, bulk[[1L]], map_symbol,"mouse")
  small <- fread(file.path(atlas, "CRC_mouse_sample_scores.csv"))[cohort=="GSE218776" & site=="Colon"]
  pilot <- file.path(dirname(atlas),"pancancer_mouse_subtype_pilot_2026-11-24/crc/inputs")
  b <- fread(file.path(pilot,"GSE218776_Amirkhah_Large_Cohort_Raw_counts_matrix.csv.gz"))
  ids <- small$sample; e218 <- symbol_matrix(as.matrix(b[, ..ids]), b[[1L]],map_id,"mouse")
  shared <- common_panel(fixed,list(series$Median,e307,e218))
  full <- common_panel(fixed,list(series$Median))
  scores <- rbindlist(lapply(names(series),function(key) score_one(m,series[[key]],full)[, reducer := key]))
  s <- scores[, c(list(profiles=.N),lapply(.SD, median)), by=.(block,batch,model,specimen,reducer,pairs), .SDcols=paste0("CMS",1:4)]
  stopifnot(all(s[, sum(profiles), by=reducer]$V1 == nrow(m)))
  s[, leader:=unname(predict_votes(as.matrix(.SD))), .SDcols=paste0("CMS",1:4)]
  s[, cms4_minus_control:=CMS4-CMS4[specimen=="Normal colon"], by=.(batch,reducer)]
  extmeta <- function(tab,label) tab[,.(sample,cohort,model,block=label)]
  compare <- rbindlist(list(
    score_one(m[model %chin% c("A","AK"),.(sample,cohort,model,block)],series$Median,shared),
    score_one(extmeta(external, "Untreated colon"),e307,shared),
    score_one(extmeta(small, "Core colon"),e218,shared)))
  contrasts <- compare[, c(list(n_A=sum(model=="A"), n_AK=sum(model=="AK")),lapply(.SD,function(z) median(z[model=="AK"])-median(z[model=="A"]))),
                       by=.(cohort,block,pairs),.SDcols=paste0("CMS",1:4)]
  deletion <- compare[, {
    a <- CMS4[model=="A"]; ak <- CMS4[model=="AK"]
    omitted <- outer(vapply(seq_along(ak),function(i) median(ak[-i]),numeric(1)),
                     vapply(seq_along(a),function(j) median(a[-j]),numeric(1)), "-")
    list(n_A=length(a),n_AK=length(ak),full_difference=median(ak)-median(a),
         deletion_min=min(omitted),deletion_max=max(omitted),deletion_patterns=length(omitted))
  },by=.(cohort,block,pairs)]
  write_result(deletion,"crc_cms4_omission")
  write_result(full,"crc_array_pairs"); write_result(shared,"crc_crosscohort_pairs")
  write_result(scores,"crc_profiles"); write_result(s,"crc_group_medians")
  write_result(compare,"crc_apc_ak_profiles"); write_result(contrasts,"crc_apc_ak_differences")
}
modes <- commandArgs(trailingOnly = TRUE)
if (!length(modes)) modes <- c("PDAC","CRC")
stopifnot(all(modes %in% c("PDAC","CRC")))
if ("PDAC" %in% modes) run_pdac()
if ("CRC" %in% modes) run_crc()
