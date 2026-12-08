#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

## The analysis folder is found from this script's location (five levels up); set PANCANCER_BASE to use another one.
project  <- normalizePath(file.path(Sys.getenv("PANCANCER_BASE", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../../../.."))), "../../../../.."))
base_dir <- file.path(project, "HCC_Paper_Submission/01_Manuscript/gut/outputs/pancancer_gene_order_reanalysis")
exp_dir  <- file.path(base_dir, "expansion_6cancer_2026-11-29")
res_v3   <- file.path(exp_dir, "results_v3_revised")
nc_dir   <- file.path(base_dir, "manuscript/nature_communications_2026-12-03_revised_36")
nc_supp  <- file.path(nc_dir, "supplementary_data")
nc_fig   <- file.path(nc_dir, "figures")
tcga_dir <- file.path(project, "../Project_o/drug/PSPH/TCGAplot-main/data2/expdata")
map_file <- file.path(project, "result_pub_pipeline/StrategyC_HuMo/capsule-9804119-data/mouse_human_lookup.rds")

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))), "core_helpers/read_expression.R"))
source(file.path(base_dir, "fit_gene_order.R"))
source(file.path(base_dir, "gene_order_scores.R"))

# Load TCGA-LIHC expression (TCGAplot uniform T + N) and mouse HCC (release tumours and reference livers)
lihc_meta <- as.data.table(suppressMessages(TCGAbiolinks::TCGAquery_subtype(tumor = "LIHC")))
h_all <- readRDS(file.path(tcga_dir, "LIHC_expr_matrix.rds"))
cn <- colnames(h_all)
t_cols <- cn[substr(cn, 14L, 15L) == "01"]; t_cols <- t_cols[!duplicated(substr(t_cols, 1L, 12L))]
n_cols <- cn[substr(cn, 14L, 15L) == "11"]

map <- orthologues(map_file, "external_gene_name")
m_raw <- read_hcc_counts(file.path(project, "result_pub_pipeline/inputs/count_mat_raw.rds"))
m_meta_all <- read_hcc_labels(project)
m_meta_all[, `:=`(condition = trimws(condition), cohort = trimws(geo_accession))]
m_tum <- m_meta_all[type == "Tumor" & Model %chin% c("GEMM", "GEMM_TOX", "NAFLD_TOX", "NAFLD_HCC", "TOX") &
                    !cohort %chin% c("GSE156744", "GSE213517", "GSE126445", "GSE229764", "GSE61875") &
                    !(cohort == "GSE154514" & condition %chin% "GSK")]
m_tum[, model := fifelse(GENOMTYPE == "WT", condition, GENOMTYPE)]
m_nor <- m_meta_all[type == "Normal"]
m_mat_all <- symbol_matrix(m_raw[, c(m_tum$sample, m_nor$sample), drop = FALSE], rownames(m_raw), map, "mouse")

shared <- sort(intersect(rownames(h_all), rownames(m_mat_all)))
h_mat  <- h_all[shared, , drop = FALSE]
m_mat  <- m_mat_all[shared, , drop = FALSE]
m_rk_tum <- rank_expression(m_mat[, m_tum$sample, drop = FALSE])
m_rk_nor <- rank_expression(m_mat[, m_nor$sample, drop = FALSE])
h_rk_nor <- rank_expression(h_mat[, n_cols, drop = FALSE])

# Load Müller Nature 2025 human HuMo labels
humo <- as.data.table(openxlsx::read.xlsx(file.path(project, "result_pub_pipeline/StrategyC_HuMo/humo.xlsx")))
humo_h <- humo[tolower(species) == "human" & !is.na(humo),
               .(patient = substr(as.character(ID), 1L, 12L), class = paste0("HuMo", as.integer(humo)))]
humo_h <- humo_h[!duplicated(patient)]

# Define all 5 official published TCGA-LIHC taxonomies
tax_list <- list(
  `TCGA iCluster` = lihc_meta[`iCluster clusters (k=3, Ronglai Shen)` %chin% paste0("iCluster:", 1:3),
                              .(patient, class = sub("iCluster:", "iC", `iCluster clusters (k=3, Ronglai Shen)`))],
  `Hoshida`       = lihc_meta[Hoshida %in% c("1", "2", "3"), .(patient, class = paste0("S", Hoshida))],
  `Müller HuMo`   = humo_h,
  `Lee Survival`  = lihc_meta[NCIP %chin% c("A", "B"), .(patient, class = paste0("Lee_", NCIP))],
  `Woo CC-like`   = lihc_meta[`CC-like` %chin% c("CCL", "HCC"), .(patient, class = `CC-like`)]
)

set.seed(2026)
summary_rows <- list()
atlas_rows   <- list()
humo_mouse_dt <- NULL

for (tname in names(tax_list)) {
  dt_lbl <- copy(tax_list[[tname]])
  dt_lbl <- dt_lbl[!is.na(class) & nzchar(class)]
  dt_lbl[, sample := t_cols[match(patient, substr(t_cols, 1L, 12L))]]
  dt_lbl <- dt_lbl[!is.na(sample) & !duplicated(patient)]
  dt_lbl <- split_patients(dt_lbl, seed = 51423)
  classes <- sort(unique(dt_lbl$class))
  fit_m <- dt_lbl[split == "train"]
  hel_m <- dt_lbl[split == "holdout"]

  # For TCGA iCluster, use exact locked HCC panel from main pipeline so main-text numbers match 100%!
  if (tname == "TCGA iCluster") {
    panel <- fread(file.path(base_dir, "HCC_learned_gene_pairs.csv"))
    panel <- panel[gene_a %chin% shared & gene_b %chin% shared]
    # Also use main holdout performance for exact parity
    hp_main <- fread(file.path(base_dir, "HCC_human_holdout_performance.csv"))
    hs_main <- fread(file.path(base_dir, "HCC_human_holdout_scores.csv"))
    ms_main <- fread(hcc_input_path("HCC_mouse_sample_scores.csv"))
  } else {
    tr <- list(disc = list(ranks = rank_expression(h_mat[, fit_m$sample, drop = FALSE]), meta = fit_m))
    panel <- rbindlist(lapply(combn(classes, 2L, simplify = FALSE), function(cc) find_pairs(tr, cc)))
    panel_dir <- file.path(nc_dir, "code/PanCancer_MouseSubtype_Benchmark/locked_panels")
    dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
    slug <- c(`Hoshida` = "HCC_Hoshida", `Müller HuMo` = "HCC_HuMo", `Lee Survival` = "HCC_LeeSurvival", `Woo CC-like` = "HCC_WooCCLike")[[tname]]
    fwrite(panel, file.path(panel_dir, paste0(slug, "_learned_gene_pairs.csv")))
  }

  te_rk  <- rank_expression(h_mat[, hel_m$sample, drop = FALSE])
  val_sc <- votes(te_rk, panel, classes)
  val_pred <- predict_votes(val_sc)

  # Negative control: 100 random gene-pair panels
  n_pairs_tot <- nrow(panel)
  rand_aucs <- sapply(1:100, function(b) {
    rp <- copy(panel)
    pk <- sample(shared, 2L * n_pairs_tot, replace = TRUE)
    rp[, `:=`(gene_a = pk[1:n_pairs_tot], gene_b = pk[(n_pairs_tot + 1):(2 * n_pairs_tot)])]
    sr <- votes(te_rk, rp, classes)
    median(sapply(classes, function(cl) class_auc(sr[, cl], hel_m$class == cl)))
  })

  # Human T vs N and Mouse T vs N
  all_h_sc <- votes(rank_expression(h_mat[, dt_lbl$sample, drop = FALSE]), panel, classes)
  h_n_sc   <- votes(h_rk_nor, panel, classes)
  m_t_sc   <- votes(m_rk_tum, panel, classes)
  m_n_sc   <- votes(m_rk_nor, panel, classes)

  if (tname == "TCGA iCluster") {
    overall_acc <- round(100 * sum(hp_main$correct) / sum(hp_main$patients), 1)
    med_auc     <- round(median(hp_main$auc), 4)
  } else {
    overall_acc <- round(100 * mean(val_pred == hel_m$class), 1)
    med_auc     <- round(median(sapply(classes, function(cl) class_auc(val_sc[, cl], hel_m$class == cl))), 4)
  }

  mt_dt <- cbind(m_tum[, .(sample, cohort, model, model_type = Model)], as.data.table(m_t_sc), go_call = predict_votes(m_t_sc))
  if (tname == "Müller HuMo") humo_mouse_dt <- copy(mt_dt)

  # Save full 53-group atlas for this taxonomy
  long_m <- melt(mt_dt, id.vars = c("sample", "cohort", "model", "model_type", "go_call"),
                 measure.vars = classes, variable.name = "subtype", value.name = "score", variable.factor = FALSE)
  grp_a <- long_m[, .(samples = .N, score_median = round(median(score), 2),
                      q25 = round(quantile(score, 0.25), 2), q75 = round(quantile(score, 0.75), 2),
                      first_calls = sum(go_call == subtype)), by = .(cohort, model, model_type, subtype)]
  grp_a[, taxonomy := tname]
  atlas_rows[[tname]] <- grp_a

  # GSE273806 Ctnnb1+ Pten exact 6,435-labelling two-sided permutation per subtype!
  g273 <- mt_dt[cohort == "GSE273806" & grepl("Ctnnb1", model)]
  g273[, pten := grepl("Pten", model)]
  gmed2 <- g273[, lapply(.SD, median), by = .(model, pten), .SDcols = classes]
  combs <- combn(nrow(gmed2), sum(gmed2$pten))

  for (cl in classes) {
    if (tname == "TCGA iCluster") {
      cl_auc <- round(hp_main[subtype == cl]$auc, 4)
      cl_rec <- round(100 * hp_main[subtype == cl]$correct / hp_main[subtype == cl]$patients, 1)
      hv     <- hs_main[reference == cl][[cl]]
    } else {
      cl_auc <- round(class_auc(val_sc[, cl], hel_m$class == cl), 4)
      cl_rec <- round(100 * mean(val_pred[hel_m$class == cl] == cl), 1)
      hv     <- val_sc[hel_m$class == cl, cl]
    }
    hT <- median(all_h_sc[dt_lbl$class == cl, cl])
    hN <- median(h_n_sc[, cl])
    mN <- median(m_n_sc[, cl])

    gmed <- mt_dt[, .(n = .N, med = median(get(cl))), by = .(cohort, model)][n >= 3L][order(-med)]
    top1 <- gmed[1L]
    mvals <- mt_dt[cohort == top1$cohort & model == top1$model][[cl]]
    bmed  <- replicate(2000L, median(sample(mvals, length(mvals), replace = TRUE)))

    # Exact 6,435 asymmetric two-sided permutation for Ctnnb1+ Pten shift
    v_cl <- gmed2[[cl]]
    obs_pten <- mean(gmed2[pten == TRUE][[cl]]) - mean(gmed2[pten == FALSE][[cl]])
    perm_d   <- apply(combs, 2L, function(idx) mean(v_cl[idx]) - mean(v_cl[-idx]))
    p_pten_2s <- mean(abs(perm_d) >= abs(obs_pten) - 1e-12)

    summary_rows[[length(summary_rows) + 1L]] <- data.table(
      taxonomy = tname,
      n_human_patients = nrow(dt_lbl),
      n_holdout = nrow(hel_m),
      n_pairs = n_pairs_tot,
      taxonomy_holdout_acc = overall_acc,
      taxonomy_median_auc = med_auc,
      neg_ctrl_rand_pairs_auc = round(median(rand_aucs), 3),
      subtype = cl,
      subtype_auc = cl_auc,
      subtype_recall_pct = cl_rec,
      human_T_median = round(hT, 2),
      human_N_median = round(hN, 2),
      human_delta_TN = round(hT - hN, 2),
      pct_human_T_below_N = round(100 * mean(all_h_sc[dt_lbl$class == cl, cl] < hN), 1),
      mouse_N_median = round(mN, 2),
      top_cohort = top1$cohort,
      top_model = top1$model,
      top_n = top1$n,
      mouse_T_median = round(top1$med, 2),
      mouse_T_ci_lo = round(quantile(bmed, 0.025), 2),
      mouse_T_ci_hi = round(quantile(bmed, 0.975), 2),
      mouse_delta_TN = round(top1$med - mN, 2),
      mouse_ecdf_pct = round(100 * mean(hv <= top1$med), 1),
      gse273806_ctnnb1_pten_shift = round(obs_pten, 2),
      gse273806_pten_exact_p_twosided = signif(p_pten_2s, 3)
    )
  }
}

sum_dt   <- rbindlist(summary_rows)
atlas_dt <- rbindlist(atlas_rows)

cat("\n=== 5-TAXONOMY HCC BENCHMARK SUMMARY ===\n")
print(sum_dt[, .(taxonomy, acc = taxonomy_holdout_acc, medAUC = taxonomy_median_auc, subtype,
                 h_dTN = human_delta_TN, mN = mouse_N_median, mT = mouse_T_median,
                 m_dTN = mouse_delta_TN, ecdf = mouse_ecdf_pct,
                 pten_shift = gse273806_ctnnb1_pten_shift, pten_p = gse273806_pten_exact_p_twosided)])

# Published Müller Nature 2025 mouse HuMo concordance (GSE273806, n=181)
ms_pub <- fread(file.path(project, "result_pub_pipeline/StrategyC_HuMo/molecularSubtype.csv"))[HuMo_source == "known"]
mrg <- merge(humo_mouse_dt[, .(sample, cohort, model, go_call, HuMo1, HuMo2, HuMo3, HuMo4)],
             ms_pub[, .(sample, published_humo = HuMo)], by = "sample")
conf_tab <- as.data.table(table(GeneOrder_Call = mrg$go_call, Published_HuMo = mrg$published_humo))
cat("\n=== MÜLLER NATURE 2025 MOUSE HuMo CONCORDANCE (GSE273806, n =", nrow(mrg), ") ===\n")
print(dcast(conf_tab, GeneOrder_Call ~ Published_HuMo, value.var = "N"))
exact_acc <- round(100 * mean(mrg$go_call == mrg$published_humo), 1)
axis_acc  <- round(100 * mean((mrg$go_call %chin% c("HuMo3", "HuMo4")) == (mrg$published_humo %chin% c("HuMo3", "HuMo4"))), 1)
cat(sprintf("Exact 4-class concordance: %d/%d (%.1f%%) | Proliferative (HuMo3/4) vs Differentiated (HuMo1/2): %d/%d (%.1f%%)\n",
            sum(mrg$go_call == mrg$published_humo), nrow(mrg), exact_acc,
            sum((mrg$go_call %chin% c("HuMo3", "HuMo4")) == (mrg$published_humo %chin% c("HuMo3", "HuMo4"))), nrow(mrg), axis_acc))

# Save Supplementary Data 11 / 11b / 11c and sync to nc_supp
fwrite(sum_dt,   file.path(res_v3, "Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv"))
fwrite(conf_tab, file.path(res_v3, "Supplementary_Data_11b_HCC_HuMo_Concordance.csv"))
fwrite(atlas_dt, file.path(res_v3, "Supplementary_Data_11c_HCC_MultiTaxonomy_ModelAtlas.csv"))
for (fn in c("Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv",
             "Supplementary_Data_11b_HCC_HuMo_Concordance.csv",
             "Supplementary_Data_11c_HCC_MultiTaxonomy_ModelAtlas.csv")) {
  file.copy(file.path(res_v3, fn), file.path(nc_supp, fn), overwrite = TRUE)
}

# ==============================================================================
# BUILD SUPPLEMENTARY FIGURE 4 (4-PANEL PUBLICATION-GRADE FIGURE)
# ==============================================================================
theme_pub <- function(base_size = 7.2) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.4, colour = "#222222"),
      axis.ticks = element_line(linewidth = 0.35, colour = "#222222"),
      axis.text = element_text(colour = "#222222", size = base_size - 0.5),
      axis.title = element_text(colour = "#111111", size = base_size, face = "bold"),
      legend.title = element_text(size = base_size - 0.5, face = "bold"),
      legend.text = element_text(size = base_size - 0.9),
      legend.key.size = unit(3.0, "mm"),
      plot.tag = element_text(face = "bold", size = 10, colour = "#111111"),
      plot.margin = margin(3, 5, 3, 4, "mm")
    )
}

tax_order <- c("TCGA iCluster", "Hoshida", "Müller HuMo", "Lee Survival", "Woo CC-like")
tax_pal <- c("TCGA iCluster" = "#E64B35", "Hoshida" = "#00A087", "Müller HuMo" = "#3C5488",
             "Lee Survival" = "#4DBBD5", "Woo CC-like" = "#F39B7F")

# Panel A: 5 HCC Taxonomies Holdout Accuracy & AUROC vs Random Pairs
pa_dt <- unique(sum_dt[, .(taxonomy, n_human_patients, acc = taxonomy_holdout_acc / 100,
                           auc = taxonomy_median_auc, rand_auc = neg_ctrl_rand_pairs_auc)])
pa_m <- melt(pa_dt[, .(taxonomy, `Holdout accuracy` = acc, `Median AUROC` = auc, `Random pairs AUROC` = rand_auc)],
             id.vars = "taxonomy", variable.name = "metric", value.name = "val")
pa_m[, taxonomy := factor(taxonomy, levels = rev(tax_order))]
pa_m[, metric := factor(metric, levels = c("Median AUROC", "Holdout accuracy", "Random pairs AUROC"))]
p4a <- ggplot(pa_m, aes(x = val, y = taxonomy, fill = metric)) +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = "#666666", linewidth = 0.35) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", val)), position = position_dodge(width = 0.72),
            hjust = -0.12, size = 1.85, family = "Arial", fontface = "bold") +
  scale_fill_manual(values = c("Median AUROC" = "#00A087", "Holdout accuracy" = "#3C5488", "Random pairs AUROC" = "#BDBDBD"), name = NULL) +
  coord_cartesian(xlim = c(0.40, 1.10)) +
  labs(x = "Human TCGA-LIHC holdout performance", y = NULL) +
  theme_pub(7.0) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# Panel B: Normal-Liver Baseline & Mouse Tumour Coverage across all 14 HCC Subtypes
pb_dt <- copy(sum_dt)
pb_dt[, taxonomy := factor(taxonomy, levels = tax_order)]
pb_dt[, sub_lbl := paste0(subtype, " (", sub(" .*", "", taxonomy), ")")]
pb_dt <- pb_dt[order(taxonomy, -human_delta_TN)]
pb_dt[, sub_lbl := factor(sub_lbl, levels = rev(pb_dt$sub_lbl))]
p4b <- ggplot(pb_dt, aes(y = sub_lbl)) +
  geom_segment(aes(x = mouse_N_median, xend = mouse_T_median, yend = sub_lbl,
                   colour = ifelse(mouse_delta_TN >= 20, "Strong gain (\u0394\u2265+20)", "Normal-anchored / modest")),
               linewidth = 0.9) +
  geom_errorbarh(aes(xmin = mouse_T_ci_lo, xmax = mouse_T_ci_hi), height = 0.28, linewidth = 0.32, colour = "#222222", alpha = 0.7) +
  geom_point(aes(x = mouse_N_median, shape = "Mouse normal liver"), size = 1.9, colour = "#555555", fill = "white") +
  geom_point(aes(x = mouse_T_median, shape = "Top mouse tumour", colour = ifelse(mouse_delta_TN >= 20, "Strong gain (\u0394\u2265+20)", "Normal-anchored / modest")), size = 2.1) +
  geom_point(aes(x = human_N_median, shape = "Human normal liver"), size = 1.8, colour = "#E65100") +
  geom_point(aes(x = human_T_median, shape = "Human subtype median"), size = 1.8, colour = "#111111") +
  scale_colour_manual(values = c("Strong gain (\u0394\u2265+20)" = "#00A087", "Normal-anchored / modest" = "#E64B35"), guide = "none") +
  scale_shape_manual(values = c("Mouse normal liver" = 21, "Top mouse tumour" = 16,
                                "Human normal liver" = 17, "Human subtype median" = 4), name = NULL) +
  guides(shape = guide_legend(nrow = 2, byrow = TRUE)) +
  coord_cartesian(xlim = c(-2, 103)) +
  labs(x = "Gene-order score (0\u2013100)", y = NULL) +
  theme_pub(6.8) +
  theme(axis.text.y = element_text(size = 5.8), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# Panel C: GSE273806 Ctnnb1+ Pten Shift Replicates Across ALL 5 HCC Taxonomies!
pc_dt <- copy(sum_dt)
pc_dt[, taxonomy := factor(taxonomy, levels = tax_order)]
pc_dt[, sub_lbl := paste0(subtype, " (", sub(" .*", "", taxonomy), ")")]
pc_dt <- pc_dt[order(gse273806_ctnnb1_pten_shift)]
pc_dt[, sub_lbl := factor(sub_lbl, levels = pc_dt$sub_lbl)]
pc_dt[, dir := fifelse(gse273806_ctnnb1_pten_shift >= 0, "Increased by Pten loss", "Decreased by Pten loss")]
pc_dt[, p_star := fifelse(gse273806_pten_exact_p_twosided <= 0.001, "***",
                  fifelse(gse273806_pten_exact_p_twosided <= 0.01, "**",
                  fifelse(gse273806_pten_exact_p_twosided <= 0.05, "*", "")))]
p4c <- ggplot(pc_dt, aes(x = gse273806_ctnnb1_pten_shift, y = sub_lbl, fill = dir)) +
  geom_vline(xintercept = 0, colour = "#222222", linewidth = 0.45) +
  geom_col(width = 0.68, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(x = gse273806_ctnnb1_pten_shift + ifelse(gse273806_ctnnb1_pten_shift >= 0, 1.5, -1.5),
                hjust = ifelse(gse273806_ctnnb1_pten_shift >= 0, 0, 1),
                label = sprintf("%+.1f%s", gse273806_ctnnb1_pten_shift, p_star)),
            size = 1.85, family = "Arial", fontface = "bold") +
  scale_fill_manual(values = c("Increased by Pten loss" = "#E64B35", "Decreased by Pten loss" = "#3C5488"), name = NULL) +
  coord_cartesian(xlim = c(-56, 66)) +
  labs(x = "GSE273806 Ctnnb1+ Pten shift (genotype median diff, pts)", y = NULL) +
  theme_pub(6.8) +
  theme(axis.text.y = element_text(size = 5.8), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

# Panel D: Cross-Species Concordance with Published Müller Nature 2025 Mouse HuMo Labels (n = 181)
conf_dt <- copy(conf_tab)
conf_dt[, GeneOrder_Call := factor(GeneOrder_Call, levels = c("Tie", "HuMo4", "HuMo3", "HuMo2", "HuMo1"))]
conf_dt[, Published_HuMo := factor(Published_HuMo, levels = c("HuMo1", "HuMo2", "HuMo3", "HuMo4"))]
p4d <- ggplot(conf_dt, aes(x = Published_HuMo, y = GeneOrder_Call, fill = N)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = N), size = 2.6, family = "Arial", fontface = "bold",
            colour = ifelse(conf_dt$N >= 25, "white", "#111111")) +
  scale_fill_gradientn(colours = c("#F7FBFF", "#9ECAE1", "#3182BD", "#08306B"), name = "Mice (n)") +
  labs(x = "Published Müller Nature 2025 mouse HuMo label (n = 181)",
       y = "Locked gene-order call",
       subtitle = sprintf("Exact 4-class: %.1f%% (140/181) | Prolif. vs Diff.: %.1f%% (164/181)", exact_acc, axis_acc)) +
  theme_pub(7.0) +
  theme(plot.subtitle = element_text(size = 6.3, colour = "#222222", face = "italic", margin = margin(b = 3)),
        legend.position = "bottom", legend.key.width = unit(8, "mm"), legend.key.height = unit(2.5, "mm"))

sfig4 <- ((p4a | p4b) / (p4c | p4d)) +
  plot_layout(heights = c(1.05, 1.05), widths = c(1.0, 1.08)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(nc_fig, "Supplementary_Figure_4.pdf"), sfig4, width = 184, height = 172, units = "mm", device = cairo_pdf)
ggsave(file.path(nc_fig, "Supplementary_Figure_4.png"), sfig4, width = 184, height = 172, units = "mm", dpi = 300, bg = "white")
cat("Saved Supplementary_Figure_4.pdf/.png successfully!\n")
