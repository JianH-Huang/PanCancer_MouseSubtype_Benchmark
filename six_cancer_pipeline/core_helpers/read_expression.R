orthologues <- function(path, mouse_column) {
  x <- as.data.table(readRDS(path))
  x <- x[hsapiens_homolog_orthology_type == "ortholog_one2one" &
           hsapiens_homolog_orthology_confidence == 1,
         .(mouse = get(mouse_column), human_id = hsapiens_homolog_ensembl_gene,
           symbol = hsapiens_homolog_associated_gene_name)]
  x <- unique(x[!is.na(mouse) & nzchar(mouse) & !is.na(human_id) & nzchar(human_id) &
                  !is.na(symbol) & nzchar(symbol)])
  unique_value <- function(z) !duplicated(z) & !duplicated(z, fromLast = TRUE)
  x[unique_value(mouse) & unique_value(human_id) & unique_value(symbol)]
}

symbol_matrix <- function(expr, keys, map, source) {
  symbols <- map$symbol[match(keys, map[[source]])]
  keep <- !is.na(symbols)
  expr <- expr[keep, , drop = FALSE]
  symbols <- symbols[keep]
  if (anyDuplicated(symbols)) {
    expr <- rowsum(expr, symbols)
    return(expr / as.numeric(table(symbols)[rownames(expr)]))
  }
  rownames(expr) <- symbols
  expr
}

align_genes <- function(train, holdout, mouse, mouse_meta, heldout_labels) {
  matrices <- c(lapply(train, `[[`, "expression"), list(holdout, mouse))
  shared <- sort(Reduce(intersect, lapply(matrices, rownames)))
  stopifnot(length(shared) > 5000L, all(mouse_meta$sample %in% colnames(mouse)),
            identical(heldout_labels$sample, colnames(holdout)))
  train <- lapply(train, function(x) {
    x$expression <- x$expression[shared, , drop = FALSE]
    stopifnot(identical(x$meta$sample, colnames(x$expression)))
    x
  })
  list(train = train, holdout = holdout[shared, , drop = FALSE], heldout_labels = heldout_labels,
       mouse = mouse[shared, mouse_meta$sample, drop = FALSE], mouse_meta = mouse_meta)
}

split_patients <- function(meta, seed) {
  stopifnot(!anyDuplicated(meta$patient), !anyDuplicated(meta$sample))
  setorder(meta, sample)
  set.seed(seed)
  meta[, split := "train"]
  indices <- meta[, .(index = .I[sample.int(.N, ceiling(.3 * .N))]), by = class]$index
  meta[indices, split := "holdout"]
  meta
}

# The frozen export is produced only by export_hcc_labels.py via tool/geo_labels.py.
# Three wild-type livers from a series excluded by SP2 are documented separately
# from its tumour-derived cell line. They serve only as reference tissues.
hcc_label_files <- local({
  paths <- unlist(lapply(sys.frames(), function(f) f$ofile))
  path <- tail(paths[basename(paths) == "read_expression.R"], 1)
  stopifnot(length(path) == 1L)
  file.path(dirname(normalizePath(path)), "hcc_labels")
})

read_hcc_labels <- function(project) {
  meta <- fread(file.path(hcc_label_files, "canonical.csv"), na.strings = "")
  ids <- fread(file.path(hcc_label_files, "../../../../../geo_inhouse/InHouse_Mouse_Analysis_Manifest.csv"))$sample
  stopifnot(!anyDuplicated(ids), setequal(meta[trimws(geo_accession) == "This study", sample], ids))
  references <- fread(file.path(hcc_label_files, "reference_livers.csv"), na.strings = "")
  stopifnot(all(references$type == "Normal"), !any(references$sample %in% meta$sample))
  rbindlist(list(meta, references), use.names = TRUE, fill = TRUE)
}

read_hcc_control_table <- function(path) {
  tab <- data.table::fread(path)
  own <- read_hcc_labels(NULL)[trimws(geo_accession) == "This study", sample]
  tab[cancer != "HCC" | cohort != "This study" | sample %chin% own]
}

hcc_input_path <- function(name) file.path(dirname(hcc_label_files), "hcc_inputs", name)

# Select release tissues as soon as the shared matrix has been deserialised.
read_hcc_counts <- function(path) {
  lab <- read_hcc_labels(NULL)
  refs <- data.table::fread(file.path(hcc_label_files, "../../../../../supplementary_data/Supplementary_Data_6f_LiverReference_SampleScores.csv"))
  counts <- readRDS(path)
  counts[, intersect(colnames(counts), union(lab$sample, refs$sample)), drop = FALSE]
}

load_hcc <- function(project, map_file) {
  tcga <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "LIHC")))
  tcga <- tcga[, .(patient, class = get("iCluster clusters (k=3, Ronglai Shen)"))]
  tcga <- tcga[class %chin% paste0("iCluster:", 1:3)]
  stopifnot(!anyDuplicated(tcga$patient))
  tcga[, class := sub("iCluster:", "iC", class, fixed = TRUE)]
  f <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/TCGA-LIHC.star_counts.tsv.gz")
  command <- paste("gzip -dc", shQuote(f))
  columns <- names(fread(cmd = command, nrows = 0L))
  sample <- columns[substr(columns, 14L, 15L) == "01" & substr(columns, 1L, 12L) %chin% tcga$patient]
  stopifnot(!anyDuplicated(substr(sample, 1L, 12L)), length(sample) == nrow(tcga))
  h <- fread(cmd = command, select = c(columns[1L], sample))
  tcga[, sample := sample[match(patient, substr(sample, 1L, 12L))]]
  tcga <- split_patients(tcga, seed = 51423)
  map <- orthologues(map_file, "external_gene_name")
  h <- symbol_matrix(as.matrix(h[, -1L]), sub("\\.[0-9]+$", "", h[[1L]]), map, "human_id")
  m <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))
  meta <- read_hcc_labels(project)
  meta[, `:=`(condition = trimws(condition), cohort = trimws(geo_accession))]
  # GEO identifies these rows as cultured cells, organoids, or pretumor tissue. GSE229764 "tumours" are a
  # c-MET/sgp53 HCC-derived cell line (MP cells 1-3); GSE61875 rows are untreated wild-type and Alb/c-Myc
  # adult livers (treatment protocol: None), recorded as tumours in the compilation (GEO check 2026-11-27).
  meta <- meta[type == "Tumor" & Model %chin% c("GEMM", "GEMM_TOX", "NAFLD_TOX", "NAFLD_HCC", "TOX") &
                 !cohort %chin% c("GSE156744", "GSE213517", "GSE126445", "GSE229764", "GSE61875") &
                 !(cohort == "GSE154514" & condition %chin% "GSK")]
  meta[, model := fifelse(GENOMTYPE == "WT", condition, GENOMTYPE)]
  stopifnot(!anyDuplicated(meta$sample), !anyNA(meta$model), all(nzchar(meta$model)))
  mouse <- symbol_matrix(m[, meta$sample, drop = FALSE], rownames(m), map, "mouse")
  fit <- tcga[split == "train"]
  held <- tcga[split == "holdout"]
  align_genes(list(`TCGA-LIHC discovery` = list(expression = h[, fit$sample, drop = FALSE], meta = fit)),
              h[, held$sample, drop = FALSE], mouse,
              meta[, .(sample, cohort, model, site = "Primary liver tumor", model_type = Model)], held)
}

# TCGA-LIHC STAR counts for every sample, including normal liver, with genes mapped as in load_hcc().
# The HCC classifier was trained on this matrix. The LIHC matrix in the TCGAplot folder is a different one (RSEM),
# and the same patients can get different scores from it.
read_lihc_star <- function(project, map_file) {
  h <- fread(cmd = paste("gzip -dc", shQuote(file.path(project, "result_pub_pipeline/StrategyC_HuMo/TCGA-LIHC.star_counts.tsv.gz"))))
  symbol_matrix(as.matrix(h[, -1L]), sub("\\.[0-9]+$", "", h[[1L]]), orthologues(map_file, "external_gene_name"), "human_id")
}

read_array <- function(path, ids) {
  shell <- paste("gzip -dc", shQuote(path), "| awk",
                 shQuote('/^!series_matrix_table_begin/{active=1;next} /^!series_matrix_table_end/{end=1;exit} active{print} END{if(!end) exit 4}'))
  columns <- fread(cmd = shell, header = TRUE, select = c("ID_REF", ids))
  stopifnot(identical(names(columns)[-1L], ids), nrow(columns) > 50000L)
  probes <- columns[[1L]]
  annotation <- AnnotationDbi::mapIds(hgu133plus2.db::hgu133plus2.db, keys = probes, column = "SYMBOL",
                                      keytype = "PROBEID", multiVals = "asNA")
  good <- !is.na(annotation[probes]) & nzchar(annotation[probes])
  symbol <- unname(annotation[probes][good])
  matrix <- rowsum(as.matrix(columns[, -1L])[good, , drop = FALSE], symbol)
  matrix / as.numeric(table(symbol)[rownames(matrix)])
}

read_orthotopic_crc <- function(archive, map, include_normal = FALSE) {
  members <- sort(untar(archive, list = TRUE))
  stopifnot(length(members) == 20L, all(grepl("^GSM[0-9]+_[[:alnum:]_.]+\\.tab\\.gz$", members)))
  matrices <- lapply(members, function(member) {
    line <- paste("tar -xOf", shQuote(archive), shQuote(member), "| gzip -dc")
    fread(cmd = line, header = FALSE, select = 1:2)[!startsWith(V1, "N_")]
  })
  genes <- matrices[[1L]][[1L]]
  stopifnot(!anyDuplicated(genes), all(vapply(matrices, function(x) identical(x[[1L]], genes), logical(1))))
  counts <- vapply(matrices, function(x) x[[2L]], numeric(length(genes)))
  sample <- sub("_.*$", "", members)
  colnames(counts) <- sample
  normals <- paste0("GSM", c(3083222, 3083227, 3083233, 3083236))
  tumors <- setdiff(sample, normals)
  stopifnot(length(tumors) == 16L, identical(tumors, sort(tumors)))
  meta <- data.table(sample = tumors, model = rep(c("BT", "BTPRZ", "BTPRZM", "AK"), each = 4L),
                     cohort = "GSE112774", site = "Orthotopic colon tumor", model_type = "Orthotopic organoids")
  if (include_normal) {
    meta <- rbind(meta, data.table(sample = normals, model = "Normal colon", cohort = "GSE112774",
                                   site = "Normal colon mucosa", model_type = "Tissue control"))
  }
  list(expression = symbol_matrix(counts[, meta$sample, drop = FALSE], genes, map, "mouse"), meta = meta)
}

load_crc <- function(project, pilot, map_file) {
  data(crcTCGAsubset, package = "CMScaller", envir = environment())
  hmeta <- as.data.table(Biobase::pData(crcTCGAsubset), keep.rownames = "sample")
  hmeta <- hmeta[as.character(CMS.Syn) %chin% paste0("CMS", 1:4), .(sample, class = as.character(CMS.Syn))]
  x <- Biobase::exprs(crcTCGAsubset)[, hmeta$sample, drop = FALSE]
  g <- as.character(Biobase::fData(crcTCGAsubset)$symbol)
  good <- !is.na(g) & nzchar(g)
  h <- rowsum(x[good, , drop = FALSE], g[good])
  h <- h / as.numeric(table(g[good])[rownames(h)])

  geo <- file.path(project, "../Project_o/DMY/AKR1C4/sorce code")
  pheno <- fread(file.path(geo, "GSE39582_phenoData.csv"))
  classes <- fread(file.path(pilot, "validation_v3/inputs/gse39582_subtypeexplorer.tsv"), select = c("Sample_ID", "CMS"))
  array_meta <- merge(classes[CMS %chin% paste0("CMS", 1:4)],
                      pheno[, .(sample = geo_accession, source_name_ch1)], by.x = "Sample_ID", by.y = "sample")
  setnames(array_meta, c("Sample_ID", "CMS"), c("sample", "class"))
  array_meta[, split := sub("^.*\\(([^)]+)\\)$", "\\1", source_name_ch1)]
  stopifnot(!anyDuplicated(array_meta$sample), nrow(array_meta) == 475L, setequal(array_meta$split, c("discovery", "validation")))
  array <- read_array(file.path(geo, "GSE39582_series_matrix.txt.gz"), array_meta$sample)
  train <- array_meta[split == "discovery"]
  held <- array_meta[split == "validation"]

  map_symbol <- orthologues(map_file, "external_gene_name")
  map_ens <- orthologues(map_file, "ensembl_gene_id")
  inputs <- file.path(pilot, "crc/inputs")
  counts <- fread(file.path(inputs, "GSE218776_Amirkhah_Large_Cohort_Raw_counts_matrix.csv.gz"))
  mice <- symbol_matrix(as.matrix(counts[, -1L]), counts[[1L]], map_ens, "mouse")
  lines <- readLines(gzfile(file.path(inputs, "GSE218776_series_matrix.txt.gz")))
  field <- function(key) {
    row <- lines[startsWith(lines, key)]
    stopifnot(length(row) == 1L)
    gsub('^"|"$', "", strsplit(row, "\t", fixed = TRUE)[[1L]][-1L])
  }
  meta <- data.table(sample = field("!Sample_description\t"),
                     site = sub("^source tissue: ", "", field('!Sample_characteristics_ch1\t"source tissue: ')))
  stopifnot(setequal(meta$sample, colnames(mice)), sum(meta$site == "Colon") == 7L)
  meta[, `:=`(model = sub("[0-9]+$", "", sample), cohort = "GSE218776", model_type = "GEMM")]
  orthotopic <- read_orthotopic_crc(file.path(pilot, "background_v2/inputs/GSE112774_RAW.tar"), map_symbol)
  shared <- sort(intersect(rownames(mice), rownames(orthotopic$expression)))
  mouse <- cbind(mice[shared, , drop = FALSE], orthotopic$expression[shared, , drop = FALSE])
  mouse_meta <- rbindlist(list(meta, orthotopic$meta), use.names = TRUE)
  align_genes(list(`TCGA COAD/READ discovery` = list(expression = h, meta = hmeta),
                   `GSE39582 discovery` = list(expression = array[, train$sample, drop = FALSE], meta = train)),
              array[, held$sample, drop = FALSE], mouse, mouse_meta, held)
}

load_brca <- function(project, map_file, inputs) {
  labels <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "BRCA")))
  labels <- labels[BRCA_Subtype_PAM50 %in% c("Basal", "Her2", "LumA", "LumB"),
                   .(patient, class = as.character(BRCA_Subtype_PAM50))]
  stopifnot(!anyDuplicated(labels$patient))
  file <- file.path(project, "../Project_o/drug/PSPH/TCGAplot-main/data2/expdata/BRCA_expr_matrix.rds")
  human <- readRDS(file)
  primary <- sort(colnames(human)[substr(colnames(human), 14L, 15L) == "01"])
  primary <- primary[!duplicated(substr(primary, 1L, 12L))]
  labels[, sample := primary[match(patient, substr(primary, 1L, 12L))]]
  labels <- split_patients(labels[!is.na(sample)], seed = 58313)
  stopifnot(!anyDuplicated(rownames(human)))
  train <- labels[split == "train"]
  held <- labels[split == "holdout"]

  map <- orthologues(map_file, "external_gene_name")
  meta <- read_brca_geo_metadata(inputs)
  count_file <- file.path(inputs, "GSE223630_gene_counts.txt.gz")
  counts <- fread(cmd = paste("gzip -dc", shQuote(count_file)), header = TRUE)
  stopifnot(nrow(counts) > 18000L, !anyDuplicated(counts[[1L]]), setequal(meta$title, names(counts)[-1L]))
  mouse <- as.matrix(counts[, meta$title, with = FALSE])
  stopifnot(all(is.finite(mouse)), all(mouse >= 0))
  colnames(mouse) <- meta$sample
  mouse <- symbol_matrix(mouse, counts[[1L]], map, "mouse")
  align_genes(list(`TCGA-BRCA discovery` = list(expression = human[, train$sample, drop = FALSE], meta = train)),
              human[, held$sample, drop = FALSE], mouse, meta, held)
}

read_series_fields <- function(path, fields, value_prefix = character()) {
  series <- readLines(gzfile(path))
  result <- lapply(fields, function(key) {
    prefix <- if (key %in% names(value_prefix)) paste0('"', value_prefix[[key]]) else ""
    row <- series[startsWith(series, paste0("!Sample_", key, "\t", prefix))]
    stopifnot(length(row) == 1L)
    gsub('^"|"$', "", strsplit(row, "\t", fixed = TRUE)[[1L]][-1L])
  })
  as.data.table(setNames(result, fields))
}

read_brca_geo_metadata <- function(inputs) {
  meta <- read_series_fields(file.path(inputs, "GSE223630_series_matrix.txt.gz"),
                             c("geo_accession", "title", "source_name_ch1"))
  stopifnot(all(meta$source_name_ch1 == "Mammary Tumor"))
  setnames(meta, "geo_accession", "sample")
  meta[, source_name_ch1 := NULL]
  meta[, model := sub("_.*$", "", title)]
  expected <- c("2153", "2208", "2224", "2225", "2250", "2336", "4T1", "9263",
                "E0771", "KPB1-A", "MMTV-NEU", "MMTV-PYMT", "T12")
  stopifnot(nrow(meta) == 82L, !anyDuplicated(meta$sample), !anyDuplicated(meta$title),
            setequal(meta$model, expected))
  meta[, `:=`(cohort = "GSE223630", site = "Mammary tumor", model_type = "Murine tumor model")]
  meta
}

read_pymt_carcinomas <- function(inputs, map_file) {
  meta <- read_series_fields(file.path(inputs, "GSE76772_series_matrix.txt.gz"),
                             c("geo_accession", "title", "description", "source_name_ch1"))
  meta <- meta[grepl("^pymt-(10|12)wk-", title)]
  meta[, stage := fifelse(startsWith(title, "pymt-10wk"), "10-week early carcinoma", "12-week late carcinoma")]
  stopifnot(nrow(meta) == 6L, !anyDuplicated(meta$geo_accession), all(table(meta$stage) == 3L),
            all(meta$source_name_ch1 %chin% c("pymt-early-carcinoma-tumor", "pymt-late-caricnoma-tumor")))
  meta[, column := sub(" ", "", tolower(description), fixed = TRUE)]
  file <- file.path(inputs, "GSE76772_pymt-RNAseq-merged-counts.txt.gz")
  counts <- fread(cmd = paste("gzip -dc", shQuote(file)), header = TRUE)
  stopifnot(nrow(counts) > 18000L, !anyDuplicated(counts[[1L]]), all(meta$column %in% names(counts)))
  mouse <- as.matrix(counts[, meta$column, with = FALSE])
  colnames(mouse) <- meta$geo_accession
  map <- orthologues(map_file, "ensembl_gene_id")
  list(expression = symbol_matrix(mouse, counts[[1L]], map, "mouse"),
       meta = meta[, .(sample = geo_accession, cohort = "GSE76772", stage)])
}

read_paad_mouse <- function(inputs, map_file) {
  symbol_map <- orthologues(map_file, "external_gene_name")
  ensembl_map <- orthologues(map_file, "ensembl_gene_id")
  read_counts <- function(file, identifier, meta, map) {
    command <- paste("gzip -dc", shQuote(file.path(inputs, file)))
    counts <- fread(cmd = command, header = TRUE, select = c(identifier, meta$column), fill = TRUE)
    stopifnot(nrow(counts) > 18000L, all(meta$column %in% names(counts)))
    counts_mat <- as.matrix(counts[, meta$column, with = FALSE])
    stopifnot(all(is.finite(counts_mat)), all(counts_mat >= 0))
    colnames(counts_mat) <- meta$geo_accession
    keys <- counts[[identifier]]
    if (identifier == "GENE") {
      base <- sub("\\.[0-9]+$", "", keys)
      ambiguous <- duplicated(base) | duplicated(base, fromLast = TRUE)
      counts_mat <- counts_mat[!ambiguous, , drop = FALSE]
      keys <- keys[!ambiguous]
    } else {
      keys <- sub("\\.[0-9]+$", "", keys)
    }
    stopifnot(!anyDuplicated(keys))
    list(expression = symbol_matrix(counts_mat, keys, map, "mouse"),
         meta = meta[, .(sample = geo_accession, cohort, model, site, model_type, title)])
  }

  graded <- read_series_fields(file.path(inputs, "GSE290898_series_matrix.txt.gz"), c("geo_accession", "title", "description"),
                               value_prefix = c(description = "Column in normCounts_Pancreata_KPC_Controls.txt: "))
  graded <- graded[grepl("^KPC Pancreas, grade [234], mouse ", title)]
  graded[, `:=`(column = sub("^.*: ", "", description), cohort = "GSE290898", model = "KPC",
                site = "Primary pancreatic tumor", model_type = sub("^KPC Pancreas, (grade [234]),.*$", "\\1", title))]
  stopifnot(identical(as.integer(table(graded$model_type)), c(3L, 9L, 4L)),
            setequal(graded$column, paste0("KPC_", 9:24)))

  fixed_age <- read_series_fields(file.path(inputs, "GSE212777_series_matrix.txt.gz"), c("geo_accession", "title"))
  fixed_age[, `:=`(column = gsub(" ", "", title, fixed = TRUE), cohort = "GSE212777",
                   model = sub(" .*$", "", title), model_type = "25-week GEMM")]
  stopifnot(identical(as.integer(table(fixed_age$model)), c(3L, 5L)))
  fixed_age[, site := fifelse(model == "KPC", "Primary pancreatic tumor", "25-week pancreas, lesion status uncertain")]

  transplant <- read_series_fields(file.path(inputs, "GSE274179_series_matrix.txt.gz"),
                                  c("geo_accession", "title", "description", "source_name_ch1"))
  stopifnot(nrow(transplant) == 8L, all(transplant$source_name_ch1 == "Pancreatic tumor"),
            all(grepl("^Pancreatic tumor, (WT|C3-/-), rep[1-4]$", transplant$title)),
            all(grepl("^(WK|CK)[0-9]+$", transplant$description)))
  transplant[, `:=`(column = description, cohort = "GSE274179",
                    model = fifelse(startsWith(description, "WK"), "KPC implant in WT host", "KPC implant in C3-null host"),
                    site = "Orthotopic pancreatic tumor", model_type = "Orthotopic transplant")]
  stopifnot(all(table(transplant$model) == 4L),
            identical(startsWith(transplant$description, "WK"), grepl(", WT,", transplant$title, fixed = TRUE)))

  cohorts <- list(
    read_counts("GSE290898_normCounts_Pancreata_KPC_Controls.txt.gz", "ENSMUSG", graded, ensembl_map),
    read_counts("GSE212777_DESeq2_Normalized_Counts.tsv.gz", "GENE", fixed_age, symbol_map),
    read_counts("GSE274179_C3KOvsWT_deg.xls.gz", "gene_id", transplant, ensembl_map)
  )
  genes <- Reduce(intersect, lapply(cohorts, function(x) rownames(x$expression)))
  mouse <- do.call(cbind, lapply(cohorts, function(x) x$expression[genes, , drop = FALSE]))
  meta <- rbindlist(lapply(cohorts, `[[`, "meta"))
  stopifnot(!anyDuplicated(meta$sample), identical(meta$sample, colnames(mouse)), nrow(meta) == 32L)
  list(mouse = mouse, meta = meta)
}

load_paad <- function(project, map_file, inputs) {
  annotated <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "PAAD")))
  labels <- annotated[`Histological type by RHH` == "Ductal adenocarcinoma",
                     .(patient, code = as.character(get("mRNA Moffitt clusters (All 150 Samples) 1basal  2classical")))]
  stopifnot(nrow(labels) == 142L, all(labels$code %chin% c("1", "2")))
  labels[, class := fifelse(code == "1", "Basal-like", "Classical")]
  file <- file.path(project, "../Project_o/drug/PSPH/TCGAplot-main/data2/expdata/PAAD_expr_matrix.rds")
  human <- readRDS(file)
  primary <- sort(colnames(human)[substr(colnames(human), 14L, 15L) == "01"])
  primary <- primary[!duplicated(substr(primary, 1L, 12L))]
  labels[, sample := primary[match(patient, substr(primary, 1L, 12L))]]
  stopifnot(!anyNA(labels$sample), !anyDuplicated(rownames(human)))
  labels <- split_patients(labels, seed = 40819)
  train <- labels[split == "train"]
  held <- labels[split == "holdout"]
  mouse <- read_paad_mouse(inputs, map_file)
  align_genes(list(`TCGA-PAAD discovery` = list(expression = human[, train$sample, drop = FALSE], meta = train)),
              human[, held$sample, drop = FALSE], mouse$mouse, mouse$meta, held)
}

