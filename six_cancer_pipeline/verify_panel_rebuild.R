#!/usr/bin/env Rscript
## Retrains the HCC, CRC, BRCA and PAAD panels from the human discovery data in memory and checks that every
## gene pair, its class labels and the row order match locked_panels/. Nothing is written.
## The CRC panel uses two discovery cohorts (TCGA COAD/READ and the GSE39582 discovery split), so it cannot
## be rebuilt with the single-cohort function in R/gene_order_benchmark.R. The LUAD and PRAD panels are
## trained by run_luad_prad_gene_order.R.
## Usage: Rscript verify_panel_rebuild.R [cancer ...]
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
base_dir <- Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../..")))
project  <- normalizePath(file.path(base_dir, "../../../../.."))
pilot    <- file.path(base_dir, "../pancancer_mouse_subtype_pilot_2026-11-24")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")
here     <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
for (f in c("read_expression.R", "fit_gene_order.R")) source(file.path(here, "core_helpers", f))
todo <- commandArgs(TRUE); if (!length(todo)) todo <- c("HCC", "CRC", "BRCA", "PAAD")
stopifnot(all(todo %chin% c("HCC", "CRC", "BRCA", "PAAD")))
key <- function(x) paste(x$gene_a, x$gene_b, x$class_a, x$class_b)
ok <- vapply(todo, function(cc) {
  d <- switch(cc, HCC = load_hcc(project, map_file), CRC = load_crc(project, pilot, map_file),
              BRCA = load_brca(project, map_file, file.path(base_dir, "inputs")),
              PAAD = load_paad(project, map_file, file.path(base_dir, "inputs")))
  training <- lapply(d$train, function(x) list(ranks = rank_expression(x$expression), meta = x$meta))
  classes  <- sort(unique(d$heldout_labels$class))
  panel    <- rbindlist(lapply(combn(classes, 2L, simplify = FALSE), function(p) find_pairs(training, p)))
  locked   <- fread(file.path(dirname(here), "locked_panels", paste0(cc, "_learned_gene_pairs.csv")))
  same     <- identical(key(panel), key(locked))
  cat(sprintf("%-4s  discovery: %s  |  %d pairs rebuilt, %d locked, %d shared  |  same pairs and order: %s\n", cc,
              paste(sprintf("%s (n=%d)", names(training), vapply(training, function(x) nrow(x$meta), 1L)), collapse = "; "),
              nrow(panel), nrow(locked), sum(key(panel) %chin% key(locked)), same))
  same
}, logical(1))
if (!all(ok)) stop("panels that differ from the locked version: ", paste(names(ok)[!ok], collapse = ", "))
cat("All rebuilt panels match the locked panels.\n")
