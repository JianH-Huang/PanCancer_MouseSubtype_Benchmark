#!/usr/bin/env Rscript
## Draws Figs. 1-7 and Supplementary Figs. 1-6 from the tables in supplementary_data/ only.
## Usage: Rscript make_figures_v8.R [package_dir] [figure names ...]
## Style: 183 mm wide, Arial 7 pt (minimum 5.5 pt), NPG colours, boxed panels, lower-case panel letters.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(ggrepel); library(ggtext); library(survival)
})
setDTthreads(1L)
args <- commandArgs(TRUE)
pkg <- if (length(args)) args[1L] else
  normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))), "../../.."))
only <- args[-1L]
sdd <- file.path(pkg, "supplementary_data"); figd <- file.path(pkg, "figures")
rd <- function(f) fread(file.path(sdd, f))
want <- function(x) !length(only) || x %in% only

## ---- style --------------------------------------------------------------------------------------
NPG <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85")
RED <- NPG[1]; CYAN <- NPG[2]; TEAL <- NPG[3]; NAVY <- NPG[4]; GREY <- "#8A8A8A"
CANCERS <- c("HCC", "CRC", "BRCA", "PAAD", "LUAD", "PRAD")
cancer_pal <- setNames(NPG[1:6], CANCERS)
SEQ <- c("#F6F8FB", "#C5CEE0", "#8093BC", "#3C5488")
fs <- function(pt) pt / .pt
theme_nc <- function(grid = c("none", "x", "y", "xy")) {
  grid <- match.arg(grid); gl <- element_line(linewidth = 0.2, colour = "grey91"); no <- element_blank()
  theme_bw(base_size = 7, base_family = "Arial") + theme(
    text = element_text(colour = "black"), axis.text = element_text(size = 6.2, colour = "black"),
    axis.title = element_text(size = 7), axis.ticks = element_line(linewidth = 0.25, colour = "black"),
    axis.ticks.length = unit(0.8, "mm"), panel.border = element_rect(fill = NA, linewidth = 0.35, colour = "black"),
    panel.grid.minor = no, panel.grid.major.x = if (grid %in% c("x", "xy")) gl else no,
    panel.grid.major.y = if (grid %in% c("y", "xy")) gl else no,
    strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.35),
    strip.text = element_text(size = 6.6, face = "bold", margin = margin(1.6, 1.6, 1.6, 1.6)),
    legend.title = element_text(size = 6.5), legend.text = element_text(size = 6.2), legend.key = no,
    legend.background = no, legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1.2, "mm"), legend.key.spacing.y = unit(0.2, "mm"), legend.key.height = unit(2.9, "mm"), legend.spacing.x = unit(1, "mm"), legend.spacing.y = unit(0.4, "mm"),
    plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = c(0, 1),
    plot.margin = margin(3.2, 2, 1.5, 3, "mm"))
}
tags <- function(p) p + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(size = 9, face = "bold", family = "Arial"))
save_fig <- function(p, stem, height, width = 183) withCallingHandlers({
  ggsave(file.path(figd, paste0(stem, ".pdf")), p, width = width, height = height, units = "mm", device = cairo_pdf, family = "Arial", bg = "white")
  ggsave(file.path(figd, paste0(stem, ".png")), p, width = width, height = height, units = "mm", dpi = 900, device = ragg::agg_png, bg = "white")
  cat(sprintf("saved %s (%g x %g mm)\n", stem, width, height))
}, warning = function(w) if (grepl("Removed [0-9]+ row", conditionMessage(w))) stop(stem, ": data dropped from the plot: ", conditionMessage(w)))
minus <- function(x) gsub("-", "−", x, fixed = TRUE)
num <- function(x, d = 1) minus(formatC(x, format = "f", digits = d))
half_up <- function(x, d = 1) floor(x * 10^d + 0.5 + 1e-9) / 10^d      # 66.25 -> 66.3, 58.75 -> 58.8
signed <- function(x, d = 1) minus(sprintf(paste0("%+.", d, "f"), x))
brk <- function(x) minus(format(x, trim = TRUE))

## gene and genotype labels: markdown, with gene symbols in italics
hcc_label <- function(x) {
  key <- c(
    Ctnnb1_Cdkn2a_Pten = "*Ctnnb1;Cdkn2a;Pten*", Ctnnb1_p53R172H_Pten = "*Ctnnb1;Trp53*-R172H;*Pten*",
    DEN_CCL4 = "DEN + CCl4", DEN = "DEN", Ctnnb1_MET = "*Ctnnb1;MET*",
    Ctnnb1_MYC_p53R172H_Cdkn2a = "*Ctnnb1;MYC;Trp53*-R172H;*Cdkn2a*", Ctnnb1_MYC_p53R172H = "*Ctnnb1;MYC;Trp53*-R172H",
    Ctnnb1_MYC_p53flHET = "*Ctnnb1;MYC;Trp53*-fl/+", Ctnnb1_MYC_p53flHOM = "*Ctnnb1;MYC;Trp53*-fl/fl",
    MYC_Cdkn2a_Pten = "*MYC;Cdkn2a;Pten*", `HBs-HepR` = "HBs-HepR", cMet_PTEN = "*c-Met;Pten*",
    KrasG12D_P53 = "*Kras*-G12D;*Trp53*", KrasG12D_PTEN = "*Kras*-G12D;*Pten*", P53_PTEN = "*Trp53;Pten*",
    `DIAMOND-HCC` = "DIAMOND-HCC", `DIO-NASH-HCC` = "DIO-NASH-HCC", Ctnnb1_NFE2L2 = "*Ctnnb1;Nfe2l2*",
    Ctnnb1_NFE2L2_MET = "*Ctnnb1;Nfe2l2;MET*", NFE2L2_MET = "*Nfe2l2;MET*", AKT_BRAF = "*AKT;BRAF*",
    AKT_EGFR = "*AKT;EGFR*", AKT_KRAS = "*AKT;KRAS*", AKT_MYC = "*AKT;MYC*", AKT_YAP = "*AKT;YAP*", MYC_Alb = "Alb-Cre;*Myc*",
    FGF19_MYC = "*FGF19;MYC*", P53_MYC = "*Trp53;MYC*", RAS_AKT = "*RAS;AKT*", MYC = "*MYC*", Ctnnb1_MYC = "*Ctnnb1;MYC*")
  stopifnot(all(x %chin% names(key))); unname(key[x])
}
plain <- function(x) gsub("*", "", x, fixed = TRUE)

sd1  <- rd("Supplementary_Data_1_SixCancer_TwoAxis.csv")
sd2  <- rd("Supplementary_Data_2_SixCancer_ModelAtlas.csv")
sd2b <- rd("Supplementary_Data_2b_Core_SampleScores.csv")
sd13 <- rd("Supplementary_Data_13_External_Validation_SampleScores.csv")
sd12 <- rd("Supplementary_Data_12_Figure_Annotations.csv")
ann  <- function(f, k) { r <- sd12[figure == f & stat_key == k]; stopifnot(nrow(r) == 1L); r }
extra <- function(r) { kv <- tstrsplit(strsplit(r$ci_or_extra, "|", fixed = TRUE)[[1L]], "=", fixed = TRUE); setNames(kv[[2L]], kv[[1L]]) }
eligible <- function(d) d$samples >= 3L &
  !grepl("Normal|normal|Metastasis|metastasis|Hyperplasia|PIN|Small Intestine|Castrate", d$site) &
  !grepl("EGFR_OFF", d$model) & d$cohort != "GSE289099"

## ---- Fig. 1 -------------------------------------------------------------------------------------
if (want("Figure_1")) {
  ta <- copy(sd1)[, cancer := factor(cancer, CANCERS)]
  ta[, sub := fifelse(subtype == "Her2", "HER2-enr.", gsub("_", "-", subtype))]
  ta[, rule := primary_specificity >= 20 & proximity >= -20]
  stopifnot(identical(ta$rule, as.logical(ta$pass_20_20_primary)), sum(ta$rule) == 5L)
  n_hi <- sum(ta$human_passes_20); n_lo <- sum(!ta$human_passes_20)
  cls <- c(sprintf("≥ 20 (%d subtypes)", n_hi), sprintf("< 20 (%d subtypes)", n_lo))
  ta[, hclass := factor(fifelse(human_passes_20, cls[1], cls[2]), cls)]
  ta[, q25 := factor(fifelse(reaches_patient_q25, "Yes", "No"), c("Yes", "No"))]
  ta[, fillc := fifelse(reaches_patient_q25, cancer_pal[as.character(cancer)], "#FFFFFF")]
  shp <- setNames(c(21, 23), cls)
  ## label positions are set by hand because the points are crowded; lead = draw a leader line
  lab1a <- rbindlist(list(
    list("HCC", "iC1", 40, -2.2, 0.5, FALSE), list("HCC", "iC2", -4, -7.5, 1, FALSE), list("HCC", "iC3", 13.75, 5.2, 0.5, FALSE),
    list("CRC", "CMS1", 21.3, -30, 0, FALSE), list("CRC", "CMS2", 21.3, -38.3, 0, FALSE), list("CRC", "CMS3", -13.75, -38, 0.5, FALSE),
    list("CRC", "CMS4", 26.6, -17.7, 0.5, FALSE), list("BRCA", "Basal", 35.4, -8.3, 1, FALSE), list("BRCA", "Her2", 24.5, -22.8, 0, TRUE),
    list("BRCA", "LumA", -42.5, -63, 0.5, FALSE), list("BRCA", "LumB", 24, -48.3, 0, FALSE), list("PAAD", "Basal-like", 11.4, -8.9, 0.5, FALSE),
    list("PAAD", "Classical", -8.8, -15, 1, FALSE), list("LUAD", "Prox_Inflam", 24.5, -25.6, 0, TRUE), list("LUAD", "Prox_Prolif", 32.2, -13.1, 0, FALSE),
    list("LUAD", "TRU", -4, -28.75, 1, TRUE), list("PRAD", "mRNA1", -1.6, -24.4, 1, FALSE), list("PRAD", "mRNA2", 38.5, -18.6, 0.5, FALSE),
    list("PRAD", "mRNA3", -8.8, -18.2, 1, TRUE)))
  setnames(lab1a, c("cancer", "subtype", "lx", "ly", "hj", "lead"))
  stopifnot(nrow(lab1a) == 19L, !anyDuplicated(lab1a[, .(cancer, subtype)]))
  lab1a <- merge(lab1a, ta[, .(cancer = as.character(cancer), subtype, sub, px = primary_specificity, py = proximity)], by = c("cancer", "subtype"))
  stopifnot(nrow(lab1a) == 19L)
  lab1a[, `:=`(cancer = factor(cancer, CANCERS), ex = fifelse(hj == 1, lx + 0.6, lx - 0.6))]
  f1a <- ggplot(ta, aes(primary_specificity, proximity)) +
    annotate("rect", xmin = 20, xmax = Inf, ymin = -20, ymax = Inf, fill = "#E9EEF6") +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = 20, linewidth = 0.3, linetype = "22", colour = NAVY) +
    geom_hline(yintercept = -20, linewidth = 0.3, linetype = "22", colour = NAVY) +
    geom_segment(data = lab1a[lead == TRUE], aes(x = px, y = py, xend = ex, yend = ly, colour = cancer), linewidth = 0.2, show.legend = FALSE) +
    geom_text(data = lab1a, aes(lx, ly, label = sub, colour = cancer, hjust = hj), size = fs(5.8), family = "Arial", show.legend = FALSE) +
    geom_errorbarh(aes(xmin = primary_spec_ci_lo, xmax = primary_spec_ci_hi, colour = cancer), height = 0, linewidth = 0.35, alpha = 0.55, show.legend = FALSE) +
    geom_point(aes(colour = cancer, shape = hclass, fill = I(fillc)), size = 1.9, stroke = 0.6) +
    geom_point(data = data.table(x = NA_real_, y = NA_real_, q = factor(c("Yes", "No"), c("Yes", "No"))),
               aes(x, y, alpha = q), na.rm = TRUE) +
    scale_colour_manual(values = cancer_pal, limits = CANCERS, name = "Cancer") +
    scale_shape_manual(values = shp, name = "Human tumour − normal") +
    scale_alpha_manual(values = c(Yes = 1, No = 1), name = "Reaches patient Q25") +
    scale_x_continuous(breaks = seq(-40, 40, 20), labels = brk, limits = c(-49, 49)) +
    scale_y_continuous(breaks = seq(-60, 0, 20), labels = brk, limits = c(-69, 7)) +
    guides(colour = guide_legend(nrow = 1, order = 1, override.aes = list(shape = 16, size = 1.8)),
           shape = guide_legend(nrow = 1, order = 2, override.aes = list(fill = "grey45", colour = "grey25")),
           alpha = guide_legend(nrow = 1, order = 3, override.aes = list(shape = 21, size = 1.9, stroke = 0.6, colour = "grey25", fill = c("grey45", "white")))) +
    labs(x = "Mouse tumour − mouse normal (points)", y = "Mouse tumour − patient median (points)") +
    theme_nc() + theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left")

  o <- ta[order(-primary_specificity)]
  o[, lab := sprintf("%s %s%s%s [%s]", cancer, sub, fifelse(n_tied_top_groups > 1L, "*", ""),
                     fifelse(grepl("FACS", sample_prep), "†", ""), fifelse(normal_ref_type == "within_study", "W", "X"))]
  o[, lab := factor(lab, rev(lab))]
  o[, dir := factor(fifelse(primary_specificity >= 0, "Above normal", "Below normal"), c("Above normal", "Below normal"))]
  f1b <- ggplot(o, aes(y = lab)) +
    geom_segment(aes(x = primary_normal_score, xend = score, yend = lab, colour = dir), linewidth = 0.8, alpha = 0.75) +
    geom_errorbarh(aes(xmin = mouse_T_ci_lo, xmax = mouse_T_ci_hi), height = 0, linewidth = 0.3, colour = "grey20") +
    geom_point(aes(x = human_q25, shape = "Patient Q25"), size = 1.7, colour = "grey45") +
    geom_point(aes(x = human_median, shape = "Patient median"), size = 1.5, stroke = 0.5, colour = "black") +
    geom_point(aes(x = primary_normal_score, shape = "Mouse normal"), size = 1.6, stroke = 0.45, fill = "white", colour = "grey25") +
    geom_point(aes(x = score, colour = dir, shape = "Top mouse tumour"), size = 1.9) +
    scale_colour_manual(values = c("Above normal" = NAVY, "Below normal" = RED), name = NULL) +
    scale_shape_manual(values = c("Top mouse tumour" = 16, "Mouse normal" = 21, "Patient Q25" = 124, "Patient median" = 4), name = NULL,
                       breaks = c("Top mouse tumour", "Mouse normal", "Patient Q25", "Patient median")) +
    scale_x_continuous(limits = c(18, 101), breaks = seq(20, 100, 20)) +
    guides(colour = guide_legend(order = 2, nrow = 1, override.aes = list(shape = NA, linewidth = 1.1)),
           shape = guide_legend(order = 1, nrow = 2, byrow = TRUE, override.aes = list(colour = "grey25"))) +
    labs(x = "Gene-order score", y = NULL) + theme_nc("y") +
    theme(axis.text.y = element_text(size = 5.9), legend.position = "bottom", legend.box = "vertical", legend.box.just = "left")

  r1 <- ann("Fig1c", "human_vs_mouse_dTN")
  stopifnot(abs(cor(ta$human_delta_TN, ta$primary_specificity, method = "spearman") - r1$effect) < 1e-3)
  ## move labels off the reference lines (label positions only)
  nx <- c(mRNA1 = -9, iC2 = -6, CMS4 = 5, CMS3 = -8, Classical = 6, `Basal-like` = 14); ny <- c(mRNA1 = 1, iC2 = 5, CMS4 = 5, CMS3 = -4, Classical = -5, `Basal-like` = -3)
  stopifnot(all(names(nx) %chin% as.character(ta$sub)))
  label_offset <- function(v) { z <- unname(v[as.character(ta$sub)]); fifelse(is.na(z), 0, z) }
  f1c <- ggplot(ta, aes(human_delta_TN, primary_specificity)) +
    annotate("rect", xmin = -Inf, xmax = 20, ymin = -Inf, ymax = Inf, fill = "#FBF1E7") +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = 20, linewidth = 0.3, linetype = "22", colour = NPG[9]) +
    geom_text_repel(aes(label = sub, colour = cancer), size = fs(5.8), family = "Arial", seed = 4, box.padding = 0.25, nudge_x = label_offset(nx), nudge_y = label_offset(ny),
                    point.padding = 0.15, min.segment.length = 0.15, segment.size = 0.2, max.overlaps = Inf, force = 2, bg.color = "white", bg.r = 0.16) +
    geom_point(aes(colour = cancer, shape = hclass), fill = "white", size = 1.8, stroke = 0.65) +
    annotate("text", x = 89, y = -44, hjust = 1, vjust = 0, size = fs(6.5), family = "Arial",
             label = sprintf("Spearman ρ = %s, n = %d", num(r1$effect, 2), r1$n)) +
    scale_colour_manual(values = cancer_pal, guide = "none") + scale_shape_manual(values = shp, guide = "none") +
    scale_x_continuous(breaks = seq(-20, 80, 20), labels = brk, limits = c(-24, 90)) +
    scale_y_continuous(breaks = seq(-40, 40, 20), labels = brk, limits = c(-46, 46)) +
    labs(x = "Human tumour − human normal (points)", y = "Mouse tumour − mouse normal (points)") + theme_nc()

  v <- rd("Supplementary_Data_9_Classifier_Validation.csv"); ca <- rd("Supplementary_Data_9c_Holdout_AUROC_CIs.csv")
  def <- rd("Supplementary_Data_9e_Centroid_Score_Definitions.csv")[centroid == "All orthologues",
              .(raw = median(raw_auc), margin = median(margin_auc)), by = cancer]
  v <- merge(v, def, by = "cancer")
  stopifnot(all(abs(v$all_orth_centroid_auc - v$raw) < .000051))
  levels_method <- c("Gene-order panel", "Centroid: raw", "Centroid: margin", "Random pairs")
  m <- melt(v[, .(cancer, n_holdout, gene_order_auc, raw, margin, neg_ctrl_rand_pairs_auc_med)],
            id.vars = c("cancer","n_holdout"), variable.name = "method", value.name = "auc")
  m[, method := factor(method, levels = c("gene_order_auc","raw","margin","neg_ctrl_rand_pairs_auc_med"), labels = levels_method)]
  order_c <- rev(CANCERS)
  m[, y := match(cancer, order_c) + c(.10,-.14,-.14,0)[as.integer(method)]]
  ca[, y := match(cancer, order_c) + .33]
  v[, y := match(cancer, order_c) - .14]
  labels <- v[match(order_c, cancer), sprintf("%s (%d)", cancer, n_holdout)]
  weak <- ca[cancer == "HCC" & subtype == "iC2"]
  f1d <- ggplot(m, aes(auc, y)) +
    geom_vline(xintercept = 0.5, linewidth = .25, colour = "grey65") +
    geom_segment(data = v, aes(x = raw, xend = margin, y = y, yend = y), inherit.aes = FALSE, colour = "grey65", linewidth = .45) +
    geom_point(data = ca, aes(auc, y), shape = 124, colour = "grey45", size = 1.4) +
    geom_point(aes(shape = method, colour = method), size = 1.9, stroke = .6) +
    geom_text(data = weak, aes(auc, y, label = "iC2"), size = fs(5.6), family = "Arial", hjust = 1.5) +
    scale_colour_manual(values = setNames(c(RED,NAVY,NAVY,"grey55"),levels_method), name = NULL) +
    scale_shape_manual(values = setNames(c(16,1,17,4),levels_method), name = NULL) +
    scale_y_continuous(breaks = seq_along(order_c), labels = labels, expand = expansion(add = .45)) +
    scale_x_continuous(limits = c(.46,1.01), breaks = seq(.5,1,.1)) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(x = "Held-out AUROC", y = NULL) + theme_nc("y") + theme(legend.position = "bottom")
  save_fig(tags((f1a | f1b) / (f1c | f1d) + plot_layout(heights = c(1.42, 1))), "Figure_1", 172)
}

## ---- shared heatmap -----------------------------------------------------------------------------
heat <- function(d, title = NULL, digits = 1, text = 5.8, ysize = 6) {
  ggplot(d, aes(col, row, fill = score)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_tile(data = d[top == TRUE], fill = NA, colour = "black", linewidth = 0.4, width = 0.95, height = 0.93) +
    geom_text(aes(label = formatC(half_up(score, digits), format = "f", digits = digits), colour = score >= 63), size = fs(text), family = "Arial", show.legend = FALSE) +
    facet_grid(rows = vars(block), scales = "free_y", space = "free_y") +
    scale_fill_gradientn(colours = SEQ, limits = c(0, 100), name = "Gene-order score") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
    scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = title) + theme_nc() +
    theme(strip.text.y = element_blank(), strip.background = element_blank(), panel.spacing = unit(1, "mm"),
          panel.border = element_blank(), axis.ticks = element_blank(), axis.text.y = element_markdown(size = ysize),
          axis.text.x.top = element_text(size = 6.3, lineheight = 0.9), plot.title = element_text(size = 7, face = "bold", hjust = 0.5, margin = margin(b = 1)),
          legend.position = "bottom", legend.key.width = unit(9, "mm"), legend.key.height = unit(2, "mm"),
          legend.title = element_text(vjust = 1, margin = margin(r = 4)))
}
mark_top <- function(d) d[, top := !block %chin% c("a_patients","b_human_normal") & abs(score - max(score)) < 1e-6, by = .(block, row)]

## ---- Fig. 2 -------------------------------------------------------------------------------------
if (want("Figure_2")) {
  norm_n <- c(HCC = 77L, CRC = 4L, BRCA = 3L, PAAD = 11L)
  norm_name <- c(HCC = "Mouse normal liver", CRC = "Mouse normal colon", BRCA = "Mouse normal mammary gland", PAAD = "Mouse normal pancreas")
  cols <- list(HCC = c("iC1", "iC2", "iC3"), CRC = paste0("CMS", 1:4), BRCA = c("Basal", "Her2", "LumA", "LumB"), PAAD = c("Basal-like", "Classical"))
  shown <- list(HCC = c("iC1", "iC2*", "iC3*"), CRC = cols$CRC, BRCA = c("Basal", "HER2-\nenriched", "Luminal\nA", "Luminal\nB"), PAAD = cols$PAAD)
  ttl <- c(HCC = "HCC iClusters", CRC = "Colorectal CMS", BRCA = "Breast PAM50", PAAD = "Pancreatic Moffitt")
  pan <- lapply(names(cols), function(cc) {
    e <- sd2[cancer == cc][eligible(sd2[cancer == cc])]
    e[, rk := frank(-round(score, 6), ties.method = "min"), by = subtype]
    key <- c("cohort", "model", "site", "model_type")
    e <- e[unique(e[rk <= 2L, ..key]), on = key]
    e[, name := switch(cc,
      HCC  = hcc_label(model),
      CRC  = paste0("*", model, "*, ", fifelse(grepl("Orthotopic", site), "orthotopic", "native colon")),
      PAAD = fifelse(grepl("implant", model), sub("KPC implant in ", "KPC implant, ", model),
                     paste0("KPC, ", sub(" GEMM", "", sub("25-week", "25 weeks", model_type)))),
      sub("NEU$", "Neu", sub("PYMT$", "PyMT", model)))]
    e[, row := if (cc %in% c("HCC", "CRC")) sprintf("%s, %s (%d)", name, cohort, samples) else sprintf("%s (%d)", name, samples)]
    first <- e[, .(best = subtype[which.max(score)], bs = max(score)), by = row]
    ord <- first[order(match(best, cols[[cc]]), -bs)]$row
    d <- e[, .(block = "c_core", row, subtype, score)]
    s1 <- sd1[cancer == cc]
    nn <- sprintf("%s (%d)", norm_name[[cc]], norm_n[[cc]])
    d <- rbind(d, s1[, .(block = "a_patients", row = "Patients, held-out median", subtype, score = human_median)],
               s1[, .(block = "b_normal", row = nn, subtype, score = cross_study_normal_score)])
    if (cc == "PAAD") {
      x <- sd13[cohort %chin% c("GSE271004", "GSE164180") & grepl("Deposited", group_or_model)]
      x[, org := tolower(sub(" .*", "", group_or_model))]
      x <- x[, .(`Basal-like` = median(score_1), Classical = median(score_2), n = .N), by = .(cohort, org)]
      x[, row := sprintf("External %s, %s origin (%d)", cohort, org, n)]
      x <- x[order(-cohort, -org)]; ext <- x$row
      d <- rbind(d, melt(x[, .(block = "d_external", row, `Basal-like`, Classical)], id.vars = c("block", "row"), variable.name = "subtype", value.name = "score"))
      ord <- c(ord, ext)
    }
    d[, row := factor(row, rev(c("Patients, held-out median", nn, ord)))]
    d[, col := factor(as.character(subtype), cols[[cc]], shown[[cc]])]
    mark_top(d); stopifnot(!anyNA(d$row), !anyNA(d$col))
    heat(d, ttl[[cc]])
  })
  p <- wrap_plots(pan, ncol = 2) + plot_layout(guides = "collect", heights = c(1, 1.22))
  save_fig(tags(p) & theme(legend.position = "bottom"), "Figure_2", 156)
}

## ---- Fig. 3 -------------------------------------------------------------------------------------
if (want("Figure_3")) {
  l <- sd2[cancer == "LUAD" & grepl("Primary lung|Normal lung", site)]
  l[, name := fcase(model == "Normal_Lung", "Normal lung", model == "EGFR_L858R;Rb1;Trp53 (EGFR_ON)", "*EGFR;Rb1;Trp53*‡",
                    model == "EGFR_L858R;Eed;Rb1;Trp53 (EGFR_ON)", "*EGFR;Eed;Rb1;Trp53*‡",
                    model == "Kras;Trp53 (TnonMet)", "*Kras;Trp53*, non-metastatic†",
                    model == "Kras;Trp53 (TMet)", "*Kras;Trp53*, metastatic†", default = paste0("*", model, "*"))]
  l[, `:=`(row = sprintf("%s, %s (%d)", name, cohort, samples), block = fifelse(model == "Normal_Lung", "b_normal", "c_core"))]
  l <- rbind(l, sd1[cancer == "LUAD", .(subtype, score = human_median, row = "Patients, held-out median", block = "a_patients")], fill = TRUE)
  lo <- l[subtype == "TRU"][order(block, -score)]$row
  l[, `:=`(row = factor(row, rev(lo)), col = factor(subtype, c("TRU", "Prox_Prolif", "Prox_Inflam"), c("TRU", "Prox-\nProlif", "Prox-\nInflam")))]
  stopifnot(uniqueN(l$row) == 14L, l[subtype == "TRU" & block != "a_patients", sum(samples)] == 102L)
  f3a <- heat(mark_top(l[, .(block, row, col, score)]), "Lung adenocarcinoma")

  q <- sd2[cancer == "PRAD" & grepl("Primary prostate|Normal prostate|Castrate|histology", site), .(site, cohort, model, samples, subtype, score)]
  hn <- rd("Supplementary_Data_2c_HumanNormalProstate_Scores.csv")
  q <- rbind(q, data.table(site = "Human", cohort = "TCGA", model = "Human normal prostate", samples = nrow(hn),
                           subtype = c("mRNA1", "mRNA2", "mRNA3"), score = c(median(hn$mRNA1), median(hn$mRNA2), median(hn$mRNA3))))
  q[, name := fcase(
    model == "Human normal prostate", model, model == "Normal_Prostate", "Normal prostate",
    model == "ERG_ON;Pten+/-", "*ERG;Pten*<sup>+/−</sup>, induced§", model == "ERG_OFF;Pten+/-", "*ERG;Pten*<sup>+/−</sup>, withdrawn§",
    model == "Pten (SKO)", "*Pten*", model == "Pten;Rb1 (DKO)" & grepl("Castrate", site), "*Pten;Rb1*, castrate-recurrent",
    model == "Pten;Rb1 (DKO)", "*Pten;Rb1*", model == "Pten;Rb1;Trp53 (TKO)", "*Pten;Rb1;Trp53*",
    model == "Nkx3.1;Pten (NP)", "*Nkx3-1;Pten*", model == "Nkx3.1;Pten;Trp53 (NPp53)", "*Nkx3-1;Pten;Trp53*",
    model == "Nkx3.1;Pten;Trp53 (NEPC)", "*Nkx3-1;Pten;Trp53*, NEPC", model == "MYC;Pten (BMPC)", "*MYC;Pten*",
    model == "Hoxb13-MYC", "Hoxb13-*MYC*", model == "Hoxb13-Cre;Pten", "Hoxb13-Cre;*Pten*", default = paste0("*", model, "*"))]
  q[, block := fcase(site == "Human", "a_patients", grepl("Normal prostate", site), "b_normal", default = "c_core")]
  q[, row := sprintf("%s, %s (%d)", name, cohort, samples)]
  q[site == "Human", block := "b_human_normal"]
  q <- rbind(q, sd1[cancer == "PRAD", .(subtype, score = human_median, row = "Patients, held-out median", block = "a_patients")], fill = TRUE)
  qo <- q[subtype == "mRNA2"][order(block, -score)]$row
  q[, `:=`(row = factor(row, rev(qo)), col = factor(subtype, c("mRNA1", "mRNA2", "mRNA3")))]
  stopifnot(uniqueN(q$row) == 19L, q[subtype == "mRNA1" & !block %chin% c("a_patients", "b_human_normal"), sum(samples)] == 101L)
  f3b <- heat(mark_top(q[, .(block, row, col, score)]), "Prostate adenocarcinoma")

  s <- sd2b[cancer == "LUAD" & subtype == "TRU"]
  tu <- s[model == "Kras;Trp53 (TnonMet)", score]; n84 <- s[model == "Normal_Lung" & cohort == "GSE84447", score]
  n19 <- s[model == "Normal_Lung" & cohort == "GSE193895", score]
  grp <- list("Sorted tumour cells, GSE84447" = tu, "Normal lung, same study" = n84, "Normal lung, GSE193895" = n19, "Normal lung, both studies" = c(n84, n19))
  lab <- sprintf("%s (%d)", names(grp), lengths(grp))
  z <- rbindlist(Map(function(v, k) data.table(row = k, score = v), grp, lab))[, row := factor(row, rev(lab))]
  zs <- z[, .(med = median(score)), by = row][, d := median(tu) - med]
  stopifnot(all.equal(zs$d, c(0, 7.5, -13.75, -12.5)))
  set.seed(3)
  f3c <- ggplot(z, aes(score, row)) +
    geom_vline(xintercept = median(tu), linewidth = 0.3, linetype = "22", colour = RED) +
    geom_point(aes(colour = row == lab[1]), size = 1.3, alpha = 0.75, position = position_jitter(width = 0, height = 0.13, seed = 3)) +
    geom_point(data = zs, aes(med, row), shape = 124, size = 4.2, colour = "black") +
    geom_text(data = zs[row != lab[1]], aes(x = 94, label = paste0("Δ = ", signed(d, 2))), hjust = 1, size = fs(6.2), family = "Arial") +
    scale_colour_manual(values = c(`TRUE` = RED, `FALSE` = NAVY), guide = "none") +
    scale_x_continuous(limits = c(52, 94), breaks = seq(50, 90, 10)) +
    labs(x = "TRU gene-order score", y = NULL) + theme_nc("x")
  left <- (f3a / f3c) + plot_layout(heights = c(2.45, 1))
  p <- (left | f3b) + plot_layout(guides = "collect", widths = c(1, 1.02))
  save_fig(tags(p) & theme(legend.position = "bottom"), "Figure_3", 131)
}

## ---- Fig. 4 -------------------------------------------------------------------------------------
if (want("Figure_4")) {
  drv <- rd("Supplementary_Data_3_TCGA_Drivers.csv")[!(cancer == "BRCA" & subtype == "Normal")]
  kg <- list(HCC = c("CTNNB1", "TP53", "ARID1A", "AXIN1"), CRC = c("APC", "KRAS", "TP53", "BRAF", "PIK3CA"),
             BRCA = c("TP53", "PIK3CA", "GATA3", "CDH1", "MAP3K1"), PAAD = c("KRAS", "TP53", "CDKN2A", "SMAD4"),
             LUAD = c("EGFR", "KRAS", "STK11", "KEAP1", "TP53"), PRAD = c("ERG_fusion", "PTEN_loss", "RB1_loss", "MYC_gain", "SPOP", "FOXA1"))
  sn <- c(Basal = "Basal", Her2 = "HER2-\nenriched", `Basal-like` = "Basal-like", Prox_Prolif = "Prox-\nProlif", Prox_Inflam = "Prox-\nInflam")
  f4a <- wrap_plots(lapply(CANCERS, function(cc) {
    d <- drv[cancer == cc & gene %chin% kg[[cc]]]
    d[, g := sub("_", " ", gene)]
    d[, g := sub("^([A-Z0-9]+)", "*\\1*", g)]
    d[, g := factor(g, rev(unique(d$g[match(kg[[cc]], d$gene)])))]
    sb <- unique(d[, .(subtype, n_patients)]); nm <- sb$subtype; names(nm) <- nm; hit <- nm %chin% names(sn); nm[hit] <- sn[nm[hit]]
    nm[] <- sprintf("%s\n(%s)", nm, format(sb$n_patients, big.mark = ",", trim = TRUE))        # patients per subtype
    d[, col := factor(nm[subtype], unname(nm))]
    ggplot(d, aes(col, g, fill = alt_pct)) + geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = sprintf("%.0f", alt_pct), colour = alt_pct >= 55), size = fs(5.8), family = "Arial", show.legend = FALSE) +
      scale_fill_gradientn(colours = c("#FDF5F2", "#F6C1B3", "#E64B35", "#A3281A"), limits = c(0, 100), name = "Patients altered (%)") +
      scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
      scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
      labs(x = NULL, y = NULL, title = sprintf("%s (n = %s)", cc, format(sum(sb$n_patients), big.mark = ","))) + theme_nc() +
      theme(panel.border = element_blank(), axis.ticks = element_blank(), axis.text.y = element_markdown(size = 6),
            axis.text.x = element_text(size = 6, lineheight = 0.85), plot.title = element_text(size = 6.8, face = "bold", hjust = 0.5, margin = margin(b = 1.2)),
            plot.margin = margin(1, 1.5, 1, 1.5, "mm"), legend.position = "bottom", legend.key.width = unit(9, "mm"),
            legend.key.height = unit(2, "mm"), legend.title = element_text(vjust = 1, margin = margin(r = 4)))
  }), ncol = 3) + plot_layout(guides = "collect") & theme(legend.position = "bottom")

  strip <- function(d, title, ylab, pal, ylim = c(20, 90)) {
    d <- copy(d)
    d[, x := if (is.factor(x)) droplevels(x) else factor(x, levels = unique(x))]
    xnames <- levels(d$x)
    d[, centre := as.integer(x) + if (uniqueN(g) == 1L) 0 else (as.integer(factor(g)) - (uniqueN(g)+1)/2) * .42]
    d[, place := centre + (seq_len(.N) - (.N+1)/2) * min(.105,.35/max(1,.N-1)), by = .(centre, score)]
    s <- d[, .(med = median(score)), by = .(centre,g)]
    ggplot(d, aes(place, score, colour = g)) +
      geom_segment(data = s, aes(x = centre-.15, xend = centre+.15, y = med, yend = med), inherit.aes = FALSE, linewidth = .5) +
      geom_point(size = 1.15, alpha = .82) +
      scale_x_continuous(breaks = seq_along(xnames), labels = xnames, limits = c(.45,length(xnames)+.55)) +
      scale_colour_manual(values = pal, name = NULL) + scale_y_continuous(limits = ylim, breaks = seq(20, 80, 20)) +
      labs(x = NULL, y = ylab, title = title) + theme_nc("y") +
      theme(axis.text.x = element_markdown(size = 5.9, lineheight = 1.05), legend.position = "bottom", legend.text = element_markdown(size = 6),
            plot.title = element_text(size = 6.8, face = "bold", hjust = 0.5, margin = margin(b = 1.2)), plot.margin = margin(1, 1.5, 1, 1.5, "mm"))
  }
  with_n <- function(d, lv, txt) { n <- d[, .N, by = k]; d[, x := factor(k, lv, sprintf("%s<br>(%d)", txt, n$N[match(lv, n$k)]))]; d }
  h <- sd2b[cancer == "HCC" & cohort == "GSE273806" & model_type == "GEMM" & model %chin% c("Ctnnb1_MYC", "Ctnnb1_Cdkn2a_Pten")]
  h[, g := factor(model, c("Ctnnb1_MYC", "Ctnnb1_Cdkn2a_Pten"), c("*Ctnnb1;MYC* (14)", "*Ctnnb1;Cdkn2a;Pten* (7)"))][, x := subtype]
  stopifnot(h[subtype == "iC1", .N, by = g][order(g)]$N == c(14L, 7L))
  b1 <- strip(h, "HCC, GSE273806", "Gene-order score", setNames(c(NAVY, RED), levels(h$g))) + guides(colour = guide_legend(nrow = 2))
  u <- sd2b[cancer == "LUAD" & cohort == "GSE164758" & subtype == "Prox_Prolif"][, `:=`(k = model, g = "a")]
  u <- with_n(u, c("Kras;Lkb1", "Kras;Lkb1;Trp53", "Kras", "Kras;Trp53"), c("*Kras;<br>Lkb1*", "*Kras;Lkb1;<br>Trp53*", "*Kras*<br>", "*Kras;<br>Trp53*"))
  b2 <- strip(u, "LUAD, GSE164758", "Prox-Prolif score", c(a = NAVY)) + theme(legend.position = "none")
  r <- sd2b[cancer == "PRAD" & cohort == "GSE90891" & subtype == "mRNA2" & grepl("Normal|Primary", site)][, `:=`(k = model, g = "a")]
  r <- with_n(r, c("Normal_Prostate", "Pten (SKO)", "Pten;Rb1 (DKO)", "Pten;Rb1;Trp53 (TKO)"), c("Normal<br>prostate", "*Pten*<br>", "*Pten;<br>Rb1*", "*Pten;Rb1;<br>Trp53*"))
  b3 <- strip(r, "PRAD, GSE90891", "mRNA2 score", c(a = NAVY)) + theme(legend.position = "none")
  e <- sd2b[cancer == "PRAD" & cohort == "GSE289099" & subtype == "mRNA2"][, `:=`(k = model, g = "a")]
  e <- with_n(e, c("ERG_OFF;Pten+/-", "ERG_ON;Pten+/-"), c("*ERG*<br>withdrawn", "*ERG*<br>induced"))
  b4 <- strip(e, "PRAD, GSE289099", "mRNA2 score", c(a = NAVY)) + theme(legend.position = "none")
  f4b <- (b1 | b2 | b3 | b4) + plot_layout(widths = c(1.3, 1.45, 1.45, 0.8))
  p <- wrap_elements(full = f4a) / wrap_elements(full = f4b) + plot_layout(heights = c(1.42, 1))
  save_fig(tags(p), "Figure_4", 146)
}

## ---- Fig. 5 -------------------------------------------------------------------------------------
if (want("Figure_5")) {
  ck <- rd("Supplementary_Data_10c_Pten_SensitivityChecks.csv")[informative == TRUE]
  main <- ann("Fig5b", "pten_sensitivity")$effect
  q25 <- sd1[cancer == "HCC" & subtype == "iC1", human_q25]
  gp <- rd("Supplementary_Data_10g_GSE273806_GenotypeMedians.csv")[Ctnnb1 == TRUE]
  gp[, myc := factor(MYC, c(TRUE, FALSE), c("***MYC*-positive**", "***MYC*-negative**"))]
  gn <- gp[, .(txt = sprintf("*Pten* %s<br>%d (%d)", fifelse(Pten[1L], "deleted", "intact"), .N, sum(n)), m = mean(iC1)), by = .(myc, MYC, Pten)][order(-MYC, Pten)]
  gp[gn, on = .(MYC, Pten), x := i.txt]; gn[, x := txt]
  for (z in list(gp, gn)) z[, x := factor(x, gn$txt)]
  dose_lv <- c("Low", "Ultra-low"); gp[, dose := factor(aav_cre_dose, dose_lv)]
  SEX_DX <- 0.3
  ## the plotted means must match the annotation table, and dose must match Pten deletion in MYC-positive genotypes
  stopifnot(!anyNA(gp$dose), gp[MYC == TRUE, all((aav_cre_dose == "Ultra-low") == Pten)], gp[MYC == FALSE, all(aav_cre_dose == "Low")],
            abs(gn[MYC == TRUE, diff(m)] - ann("Fig5a", "myc_positive_dose_confounded")$effect) < 0.006,
            abs(gn[MYC == FALSE, diff(m)] - ann("Fig5a", "myc_negative_same_dose")$effect) < 0.006)
  ## the one Pten-deleted genotype with both sexes: male and female medians beside the combined point
  sx <- rd("Supplementary_Data_10j_GSE273806_SexComparison.csv")[genotype == "Ctnnb1_MYC_p53R172H_Cdkn2a_Pten" & subtype == "iC1"]
  mixed <- gp[n_female > 0 & n_male > 0 & Pten == TRUE]
  stopifnot(nrow(sx) == 1L, nrow(mixed) == 1L, mixed$model == sx$genotype, abs(mixed$iC1 - sx$median_all) < 1e-9,
            mixed$n_male == sx$n_male, mixed$n_female == sx$n_female)
  sx2 <- data.table(myc = mixed$myc, x = mixed$x, who = c("Males", "Females"), iC1 = c(sx$median_male, sx$median_female))
  f5dose <- ggplot(gp, aes(x, iC1)) + geom_blank() +      # sets the discrete x axis before the numeric layers
    geom_segment(data = data.table(myc = mixed$myc, x = mixed$x, lo = sx$median_female, hi = sx$median_male), inherit.aes = FALSE,
                 aes(x = as.numeric(x) + SEX_DX, xend = as.numeric(x) + SEX_DX, y = lo, yend = hi), linewidth = 0.3, linetype = "22", colour = RED) +
    geom_hline(yintercept = q25, linewidth = 0.3, linetype = "22", colour = "grey45") +
    geom_errorbar(data = gn, aes(x = x, y = m, ymin = m, ymax = m), width = 0.5, linewidth = 0.6, inherit.aes = FALSE) +
    geom_point(aes(colour = dose, shape = dose), size = 1.8, alpha = 0.85, position = position_jitter(width = 0.13, height = 0, seed = 11)) +
    geom_point(data = sx2, aes(x = as.numeric(x) + SEX_DX, y = iC1), shape = 2, size = 1.7, stroke = 0.5, colour = RED, inherit.aes = FALSE) +
    geom_text(data = sx2, aes(x = as.numeric(x) + SEX_DX, y = iC1 + ifelse(who == "Males", 1, -1) * 2.2, label = who), size = fs(5.6),
              family = "Arial", colour = RED, inherit.aes = FALSE) +
    facet_wrap(~myc, scales = "free_x") +
    scale_colour_manual(values = setNames(c(NAVY, RED), dose_lv), name = "AAV-Cre dose") +
    scale_shape_manual(values = setNames(c(16, 17), dose_lv), name = "AAV-Cre dose") +
    scale_y_continuous(limits = c(35, 78), breaks = seq(40, 70, 10)) +
    labs(x = NULL, y = "Genotype median iC1 score") + theme_nc("y") +
    theme(axis.text.x = element_markdown(size = 6.1, lineheight = 1.1), strip.text = element_markdown(size = 6.6, face = "plain"), legend.position = "bottom")
  fam <- c("Panel length", "Input unit", "Training refit", "Drop one genotype")
  cn <- ck[, .N, by = family]
  ck[, row := factor(family, fam, sprintf("%s (%d)", c("Panel length", "Expression unit", "Training refit", "Leave one genotype out"), cn$N[match(fam, cn$family)]))]
  f5a <- ggplot(ck, aes(estimate, row)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = main, linewidth = 0.35, linetype = "22", colour = RED) +
    geom_point(position = position_jitter(width = 0, height = 0.17, seed = 8), size = 1.3, alpha = 0.7, colour = NAVY) +
    geom_point(data = ck[, .(estimate = median(estimate)), by = row], shape = 124, size = 4.2) +
    scale_x_continuous(limits = c(0, 31), breaks = seq(0, 30, 10)) +
    labs(x = "*MYC*-adjusted *Pten* difference in iC1 (points)", y = NULL) + theme_nc("x") + theme(axis.title.x = element_markdown(size = 7))

  rich <- function(...) geom_richtext(..., fill = NA, label.colour = NA, label.padding = unit(0, "mm"), size = fs(6.2), family = "Arial")

  pw <- rd("Supplementary_Data_10e_Human_iCluster_PathwayFrequencies.csv")
  wp <- c("Wnt pathway (CTNNB1, AXIN1, APC, ZNRF3, RNF43)", "PI3K / AKT / mTOR pathway", "PTEN alone")
  ws <- c("**Wnt pathway**", "**PI3K–AKT–mTOR**", "***PTEN* only**")
  h5 <- melt(pw[alteration %chin% wp], id.vars = c("alteration", "fisher_p"), measure.vars = c("iC1_pct", "iC2_pct", "iC3_pct"), variable.name = "cl", value.name = "pct")
  h5[, `:=`(cl = sub("_pct", "", cl), al = factor(alteration, wp, ws))]
  f5c <- ggplot(h5, aes(cl, pct, fill = cl)) + geom_col(width = 0.66) +
    geom_text(aes(label = pct), vjust = -0.45, size = fs(6), family = "Arial") +
    rich(data = unique(h5[, .(al, fisher_p)]), inherit.aes = FALSE, aes(x = 2, y = 58,
         label = fifelse(fisher_p < 1e-4, "*P* < 0.0001", fifelse(fisher_p < 0.001, sprintf("*P* = %.4f", fisher_p), sprintf("*P* = %.3f", fisher_p))))) +
    facet_wrap(~al, nrow = 1) + scale_fill_manual(values = c(iC1 = RED, iC2 = CYAN, iC3 = NAVY), guide = "none") +
    scale_y_continuous(limits = c(0, 62), breaks = seq(0, 60, 20), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "TCGA-LIHC patients altered (%)") + theme_nc("y") +
    theme(strip.text = element_markdown(size = 6.4, face = "plain", margin = margin(1.6, 1, 1.6, 1)))

  g5 <- rd("Supplementary_Data_10f_BetaCatenin_GroupScores.csv")
  g5[, cl := fcase(grepl("Ctnnb1", model) & grepl("Pten|PTEN", model), "Ctnnb1 + Pten", grepl("Ctnnb1", model), "Ctnnb1, no Pten", default = "No Ctnnb1")]
  ks <- c("No Ctnnb1" = "wnt_vs_iC1_no_ctnnb1", "Ctnnb1, no Pten" = "wnt_vs_iC1_ctnnb1_no_pten", "Ctnnb1 + Pten" = "wnt_vs_iC1_ctnnb1_pten")
  st <- rbindlist(lapply(names(ks), function(z) ann("Fig5d", ks[[z]])[, .(cl = z, n, effect)]))
  stopifnot(identical(st$n, g5[, .N, by = cl][match(st$cl, cl), N]))
  st[, txt := sprintf("%s (n = %d): ρ = %s", c("No *Ctnnb1*", "*Ctnnb1*, no *Pten*", "*Ctnnb1* + *Pten*"), n, signed(effect, 2))]
  pal5 <- setNames(c(CYAN, NAVY, RED), st$txt); sh5 <- setNames(c(15, 17, 16), st$txt)
  g5[, key := factor(st$txt[match(cl, st$cl)], st$txt)]
  f5d <- ggplot(g5, aes(wnt_rank, iC1, colour = key, shape = key)) +
    geom_hline(yintercept = q25, linewidth = 0.3, linetype = "22", colour = "grey45") +
    annotate("text", x = 0.29, y = q25 + 1.8, label = "Patient Q25", hjust = 0, size = fs(5.8), family = "Arial", colour = "grey35") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.45, linetype = "42", show.legend = FALSE) +
    geom_point(size = 1.6, alpha = 0.85) +
    scale_colour_manual(values = pal5, name = NULL) + scale_shape_manual(values = sh5, name = NULL) +
    scale_x_continuous(limits = c(0.28, 0.97), breaks = seq(0.3, 0.9, 0.2)) + scale_y_continuous(limits = c(35, 78), breaks = seq(40, 70, 10)) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
    labs(x = "β-catenin target score (mean within-sample rank)", y = "Group median iC1 score") + theme_nc() +
    theme(legend.position = "bottom", legend.text = element_markdown(size = 6.2))
  save_fig(tags((f5dose | f5a) / (free(f5c, "label", "l") | f5d) + plot_layout(heights = c(1.15, 1.4))), "Figure_5", 142)
}

## ---- Fig. 6 -------------------------------------------------------------------------------------
if (want("Figure_6")) {
  g <- rd("Supplementary_Data_6c_Fig6_HCC_SameStudy_SourceData.csv")
  a6 <- extra(ann("Fig6a", "iC2_reference"))
  d <- g[subtype == "iC2"][order(tumour_median, -matched_median, cohort, model)]
  d[, src := fifelse(cohort == "This study", "this study", fifelse(cohort == "GSE67790", "GSE67790‡", cohort))]
  d[, row := sprintf("%s, %s (%d)", hcc_label(model), src, n)][, row := factor(row, row)]
  cnt <- function(x) paste(sum(x < -1e-9), sum(abs(x) <= 1e-9), sum(x > 1e-9), sep = "/")
  stopifnot(nrow(d) == 25L, cnt(d$tumour_minus_matched) == a6[["matched"]], cnt(d[(has_compiled_reference)]$tumour_minus_control) == a6[["compiled18"]],
            cnt(d[cohort != "GSE67790"]$tumour_minus_matched) == a6[["without_GSE67790"]],
            sum(d$tumour_median >= d$human_q25 - 1e-9) == as.integer(a6[["reach_q25"]]))
  lp <- melt(d[, .(row, `Tumour` = tumour_median, `Non-tumour liver, as compiled` = control_median, `Non-tumour liver, best matched` = matched_median)],
             id.vars = "row", variable.name = "what", value.name = "score")[!is.na(score)]
  stopifnot(nrow(lp) == 25L + 18L + 25L)
  f6a <- ggplot(d, aes(y = row)) +
    geom_vline(xintercept = d$human_q25[1], linewidth = 0.3, linetype = "22", colour = "grey40") +
    geom_segment(aes(x = tumour_median, xend = matched_median, yend = row), linewidth = 0.4, colour = "grey70") +
    geom_point(data = lp, aes(score, row, colour = what, shape = what, size = what), stroke = 0.5) +
    scale_colour_manual(values = setNames(c(RED, CYAN, NAVY), levels(lp$what)), name = NULL) +
    scale_shape_manual(values = setNames(c(16, 2, 17), levels(lp$what)), name = NULL) +
    scale_size_manual(values = setNames(c(1.8, 3.0, 1.45), levels(lp$what)), name = NULL) +
    scale_x_continuous(limits = c(28, 69), breaks = seq(30, 60, 10)) + labs(x = "Median iC2 score", y = NULL) + theme_nc("y") +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1), size = guide_legend(ncol = 1)) +
    theme(axis.text.y = element_markdown(size = 5.8), legend.position = "bottom")

  b <- copy(g[subtype == "iC1"])[, id := paste(cohort, model)]
  ax <- c("Tumour\nscore", "Gain over\nmatched liver")
  hi <- c("This study AKT_MYC" = NAVY, "GSE242953 FGF19_MYC" = CYAN, "GSE242953 P53_MYC" = CYAN, "This study MYC_Alb" = TEAL,
          "GSE130668 HBs-HepR" = RED, "GSE215098 MYC_Alb" = NPG[9])
  txt <- c("This study AKT_MYC" = "***AKT;MYC***", "GSE242953 FGF19_MYC" = "***FGF19;MYC***", "GSE242953 P53_MYC" = "***Trp53;MYC***",
           "This study MYC_Alb" = "**Alb-Cre;*Myc*, this study**", "GSE130668 HBs-HepR" = "**HBs-HepR**", "GSE215098 MYC_Alb" = "**Alb-Cre;*Myc*, GSE215098**")
  stopifnot(nrow(b) == 25L, all(names(hi) %chin% b$id), identical(names(hi), names(txt)))
  lg <- melt(b[, .(id, s = rank25_tumour_score, m = rank25_matched_gain)], id.vars = "id", variable.name = "k", value.name = "rank")
  lg[, x := match(as.character(k), c("s", "m"))]
  setorder(lg, x, rank, id)
  lg[, y := rank + (seq_len(.N) - (.N + 1) / 2) * fifelse(.N > 1L, 0.42, 0), by = .(x, rank)]
  lg[, hl := fifelse(id %chin% names(hi), id, "other")]
  ll <- lg[hl != "other" & x == 2][, lab := txt[id]][order(y)]
  ll[, ly := y]; for (q in seq_len(nrow(ll))[-1L]) set(ll, q, "ly", max(ll$ly[q], ll$ly[q - 1L] + 0.95))     # keep the labels apart
  f6b <- ggplot(lg, aes(x, y, group = id)) +
    geom_line(data = lg[hl == "other"], colour = "grey82", linewidth = 0.35) + geom_point(data = lg[hl == "other"], colour = "grey82", size = 0.8) +
    geom_line(data = lg[hl != "other"], aes(colour = hl), linewidth = 0.75) + geom_point(data = lg[hl != "other"], aes(colour = hl), size = 1.7) +
    geom_richtext(data = ll, aes(x = 2.07, y = ly, label = lab, colour = hl), hjust = 0, size = fs(6), family = "Arial",
                  fill = NA, label.colour = NA, label.padding = unit(0, "mm")) +
    scale_colour_manual(values = hi, guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = ax, limits = c(0.85, 3.2)) + scale_y_reverse(breaks = c(1, 5, 10, 15, 20, 25), limits = c(25.9, 0.2)) +
    labs(x = NULL, y = sprintf("Rank among %d groups (iC1)", nrow(b))) + theme_nc()

  lv <- rd("Supplementary_Data_6f_LiverReference_SampleScores.csv")
  lv[, grp := sprintf("%s, %s (%d)", cohort, sub(" \\(CCl4 exposure not stated\\)", "§", liver_group), .N), by = .(cohort, liver_group)]
  md <- lv[, .(med = median(iC1)), by = grp][order(med, grp)]
  lv[, grp := factor(grp, md$grp)]; md[, grp := factor(grp, md$grp)]
  stopifnot(nrow(lv) == 126L, nrow(md) == 26L, sum(lv$in_compiled_control) == 77L)
  reference_labels <- c(sprintf("In the compilation (%d)", sum(lv$in_compiled_control)), sprintf("Added here (%d)", sum(!lv$in_compiled_control)))
  lv[, kind := factor(in_compiled_control, c(TRUE, FALSE), reference_labels)]
  lv[, point_y := as.integer(grp) + (seq_len(.N) - (.N+1)/2) * min(.28,.78/max(1,.N-1)), by = .(grp,iC1)]
  f6c <- ggplot(lv, aes(iC1, point_y)) +
    geom_point(aes(colour = kind), size = .76, stroke = .15, alpha = .85, position = "identity") +
    geom_point(data = md, aes(med, as.integer(grp)), shape = 124, size = 2.6) +
    scale_y_continuous(breaks = seq_along(levels(lv$grp)), labels = levels(lv$grp), expand = expansion(add = .5)) +
    scale_colour_manual(values = setNames(c(CYAN, NAVY), levels(lv$kind)), name = NULL) +
    scale_x_continuous(limits = c(25, 5 * ceiling(max(lv$iC1) / 5 + 0.2)), breaks = seq(30, 70, 10)) + labs(x = "iC1 score of non-tumour liver", y = NULL) + theme_nc("y") +
    theme(axis.text.y = element_text(size = 5.6), legend.position = "bottom")

  cs <- rd("Supplementary_Data_6d_Fig6_Contrasts_SourceData.csv")
  pos3 <- c(iC3 = 1, iC2 = 2, iC1 = 3)
  lolli <- function(x, xl, lim) {
    x[, y := pos3[subtype] + fifelse(as.integer(kind) == 1L, 0.17, -0.17)]
    ggplot(x, aes(estimate, y, colour = kind, shape = kind)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
      geom_segment(aes(x = 0, xend = estimate, yend = y), linewidth = 0.45, show.legend = FALSE) + geom_point(size = 1.7) +
      scale_colour_manual(values = setNames(c(NAVY, RED), levels(x$kind)), name = NULL) +
      scale_shape_manual(values = setNames(c(16, 17), levels(x$kind)), name = NULL) +
      scale_x_continuous(limits = lim, breaks = c(-20, 0, 20), labels = brk) + scale_y_continuous(breaks = 1:3, labels = names(pos3), limits = c(0.55, 3.45)) +
      labs(x = xl, y = NULL) + theme_nc() + theme(legend.position = "bottom", axis.title.x = element_markdown(size = 7))
  }
  t6 <- cs[grepl("^Fig6d", panel)][, c("arm", "kind") := tstrsplit(contrast, "|", fixed = TRUE)]
  t6[, `:=`(arm = factor(arm, c("AKT_cMet", "AKT_NRas"), c("AKT + c-Met", "AKT + NRas")), kind = factor(kind, c("Tumour scores", "Relative to WT"), c("Bulk liver", "Minus wild-type shift")))]
  f6d <- lolli(t6, "Mean TAA − saline shift (points)", c(-21, 21)) + facet_wrap(~arm, nrow = 1)
  e6 <- cs[grepl("^Fig6e", panel)][, label := fifelse(cohort == "GSE215098", sprintf("%s, paired (%d)", cohort, n_tumour), sprintf("%s (%d/%d)", cohort, n_tumour, n_control))][, kind := factor(label, unique(label[order(match(cohort, c("GSE215098", "This study")))]))]
  f6e <- lolli(e6, "Alb-Cre;*Myc* − liver (points)", c(-25, 25)) + guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
  n6 <- cs[grepl("^Fig6f", panel)][, label := sprintf("%s (%d/%d)", cohort, n_tumour, n_control)][, kind := factor(label, unique(label[order(cohort)]))]
  f6f <- lolli(n6, "DEN − liver (points)", c(-25, 25)) + guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
  right <- f6d / (f6e | f6f) + plot_layout(heights = c(1, 1))
  p <- (free(f6a, "label", "b") | f6b) / (f6c | right) + plot_layout(heights = c(1, 1.04))
  save_fig(tags(p), "Figure_6", 190)
}

## ---- Fig. 7 -------------------------------------------------------------------------------------
if (want("Figure_7")) {
  st <- rd("Supplementary_Data_4c_TME_Sensitivity_Stats.csv"); mt <- rd("Supplementary_Data_4b_TME_Conservation_WithControlsAndTPM.csv")
  rnd <- rd("Supplementary_Data_4d_TME_RandomGeneControls.csv")
  pl <- c(CD8_Cytotoxic = "CD8-related", IFNg_AntigenPres = "IFN-γ / antigen presentation", CAF_TGFb_Stroma = "CAF / TGF-β",
          Macrophage_Myeloid = "Myeloid / macrophage", CellCycle_Prolif = "Cell cycle", Housekeeping_Ctrl = "Housekeeping",
          Ribosomal_Ctrl = "Ribosomal", OXPHOS_Ctrl = "OXPHOS", Random = "Random, rank-matched")
  w <- rbind(st[tme_program %chin% names(pl), .(k = tme_program, a = median_delta_orig, b = median_delta_tpm)],
             data.table(k = "Random", a = median(rnd$rand_hrk_orig), b = median(rnd$rand_hrk_tpm)))
  w[, row := factor(pl[k], rev(pl))]
  w[, block := factor(fifelse(k %chin% names(pl)[1:4], "Immune and stromal", fifelse(k == "CellCycle_Prolif", "Cycle", "Controls")),
                      c("Immune and stromal", "Cycle", "Controls"))]
  ue <- rd("Supplementary_Data_4e_TME_UnitSensitivity.csv")          # the plotted values must match the main and original-unit rows
  um <- function(v) ue[version == v][match(w[k != "Random", k], tme_program), median_gap]
  stopifnot(max(abs(um("As deposited") - w[k != "Random", a])) < 0.0051, max(abs(um("Length-normalised") - w[k != "Random", b])) < 0.0051)
  wl <- melt(w, measure.vars = c("a", "b"), variable.name = "u", value.name = "gap")
  wl[, u := factor(u, c("a", "b"), c("Original units", "Length-normalised, both species"))]
  f7a <- ggplot(w, aes(y = row)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_segment(aes(x = a, xend = b, yend = row), linewidth = 0.5, colour = "grey75") +
    geom_point(data = wl, aes(gap, row, colour = u, shape = u), size = 1.9, fill = "white", stroke = 0.55) +
    facet_grid(rows = vars(block), scales = "free_y", space = "free_y") +
    scale_colour_manual(values = c("Original units" = NAVY, "Length-normalised, both species" = RED), name = NULL) +
    scale_shape_manual(values = c("Original units" = 21, "Length-normalised, both species" = 16), name = NULL) +
    scale_x_continuous(limits = c(-18, 8), breaks = seq(-15, 5, 5), labels = brk) +
    labs(x = "Median mouse − human gap (percentile points)", y = NULL) + theme_nc("x") +
    theme(strip.text.y = element_blank(), strip.background = element_blank(), panel.spacing = unit(0.8, "mm"), legend.position = "bottom")

  pr <- mt[tme_program %chin% c("CellCycle_NoOverlap", "CD8_Cytotoxic")]
  pr[, `:=`(cancer = factor(cancer, CANCERS), f = factor(tme_program, c("CellCycle_NoOverlap", "CD8_Cytotoxic"), c("Proliferation, 3 genes", "CD8-related, 7 genes")))]
  srt <- pr[cohort == "GSE84447"]; stopifnot(nrow(srt) == 2L, srt[, all(cancer == "LUAD" & subtype == "TRU")])
  f7b <- ggplot(pr, aes(human_score, mouse_score, colour = cancer)) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "22", colour = "grey45") + geom_point(size = 1.6, alpha = 0.9) +
    geom_point(data = srt, aes(shape = "Sorted tumour cells"), size = 2.9, stroke = 0.55, colour = "black") +
    geom_blank(aes(x = mouse_score, y = human_score)) +
    facet_wrap(~f, scales = "free") + scale_colour_manual(values = cancer_pal, name = NULL) +
    scale_shape_manual(values = c("Sorted tumour cells" = 1), name = NULL) +
    guides(colour = guide_legend(nrow = 1, order = 1), shape = guide_legend(order = 2)) +
    labs(x = "Human subtype score (percentile)", y = "Matched mouse score (percentile)") + theme_nc() +
    theme(legend.position = "bottom", legend.box = "vertical")

  ms <- rd("Supplementary_Data_5b_GSE304115_ModelLevel_SourceData.csv")
  ch <- merge(ms[treatment == "Carboplatin + Paclitaxel"], ms[treatment == "anti-PD1 + anti-CTLA4", .(model, icb = delta_os)], by = "model", all.x = TRUE)
  stopifnot(nrow(ch) == 16L, sum(is.na(ch$icb)) == 4L)
  guide_line <- function(col) geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.45, linetype = "42", colour = col)
  f7c <- ggplot(ch, aes(base_CD8_Cytotoxic, delta_os)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + guide_line("grey45") +
    geom_text_repel(aes(label = fifelse(model %chin% c("E0771", "KPB1-A", "KPB1-B", "MMTV-Neu", "p53RB-626"), model, "")), size = fs(5.8), family = "Arial",
                    seed = 3, box.padding = 0.5, point.padding = 0.35, min.segment.length = 0.1, segment.size = 0.2, max.overlaps = Inf,
                    nudge_x = fifelse(ch$model %chin% c("KPB1-A", "KPB1-B"), 3.2, fifelse(ch$model == "MMTV-Neu", 4, 0)),
                    nudge_y = fifelse(ch$model == "KPB1-A", 6, fifelse(ch$model == "KPB1-B", 0.5, fifelse(ch$model == "MMTV-Neu", 5, 0)))) +
    geom_point(data = ch[!is.na(icb)], aes(fill = icb), shape = 21, size = 2.1, stroke = 0.35) +
    geom_point(data = ch[is.na(icb)], aes(shape = "Not tested"), size = 1.9, stroke = 0.4, fill = "white") +
    scale_fill_gradient2(low = NAVY, mid = "white", high = RED, midpoint = 0, name = "ICB ΔOS (days)", breaks = c(0, 20, 40)) +
    scale_shape_manual(values = c("Not tested" = 23), name = NULL) +
    scale_x_continuous(limits = c(10, 47), breaks = seq(10, 40, 10)) + scale_y_continuous(limits = c(-16, 62), breaks = seq(0, 50, 25), labels = brk) +
    guides(fill = guide_colourbar(order = 1, barwidth = unit(18, "mm"), barheight = unit(2, "mm"), title.vjust = 1)) +
    labs(x = "Untreated CD8-related score", y = "Chemotherapy ΔOS (days)") + theme_nc() + theme(legend.position = "bottom")
  tr <- ms[treatment == "Trametinib"]; stopifnot(nrow(tr) == 16L)
  f7d <- ggplot(tr, aes(CellCycle_Prolif, delta_os)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + guide_line("grey45") +
    geom_text_repel(aes(label = fifelse(model %chin% c("2208", "2153", "MMTV-Neu", "C3-TAG", "E0771"), model, "")), size = fs(5.8), family = "Arial",
                    seed = 9, box.padding = 0.5, point.padding = 0.35, min.segment.length = 0.1, segment.size = 0.2, max.overlaps = Inf) +
    geom_point(aes(fill = delta_LumA), shape = 21, size = 2.1, stroke = 0.35) +
    scale_fill_gradient2(low = NAVY, mid = "white", high = TEAL, midpoint = 0, name = "LumA change (points)", breaks = c(0, 10, 20)) +
    guides(fill = guide_colourbar(barwidth = unit(18, "mm"), barheight = unit(2, "mm"), title.vjust = 1)) +
    labs(x = "On-treatment cell-cycle score", y = "Trametinib ΔOS (days)") + theme_nc() + theme(legend.position = "bottom")
  save_fig(tags((f7a | f7b) / (free(f7c, "label", "l") | f7d) + plot_layout(heights = c(1, 1), widths = c(1, 1.15))), "Figure_7", 136)
}

## ---- Supplementary Fig. 1 -----------------------------------------------------------------------
margin_of <- function(d, target, others) d[[target]] - do.call(pmax, d[, ..others])
wide <- function(cc) dcast(sd2b[cancer == cc], sample + cohort + model + site + model_type ~ subtype, value.var = "score")
if (want("Supplementary_Figure_1")) {
  h <- wide("HCC")[model == "MYC_Alb"]; h[, `:=`(m = margin_of(h, "iC1", c("iC2", "iC3")), row = fifelse(cohort == "This study", "This study", cohort))]
  c1 <- wide("CRC")[model == "AK" & site != "Small Intestine"]; c1[, `:=`(m = margin_of(c1, "CMS4", paste0("CMS", 1:3)), row = fifelse(site == "Colon", "Native colon", "Orthotopic"))]
  b <- wide("BRCA")[model %chin% c("MMTV-PyMT", "MMTV-PYMT")]; b[, `:=`(m = margin_of(b, "Basal", c("Her2", "LumA", "LumB")), row = "GSE223630")]
  y <- sd13[cohort == "GSE76772"]; y <- y[, .(m = score_1 - pmax(score_2, score_3, score_4), row = paste0("GSE76772, ", sub("-week.*", " weeks", published_phenotype)))]
  b <- rbind(b[, .(m, row)], y)
  k <- wide("PAAD"); k[, m := Classical - `Basal-like`]
  k[, row := fcase(grepl("C3-null", model), "Implant, C3-null host", grepl("WT host", model), "Implant, WT host", model_type == "25-week GEMM", "25 weeks", default = sub("^g", "G", model_type))]
  stopifnot(nrow(h) == 19L, nrow(c1) == 9L, nrow(b) == 11L, nrow(k) == 27L)
  mp <- function(d, title, lv) {
    n <- d[, .N, by = row]; lv <- lv[lv %chin% n$row]; stopifnot(setequal(lv, n$row))
    d[, r := factor(row, rev(lv), rev(sprintf("%s (%d)", lv, n$N[match(lv, n$row)])))]
    d[, hi := factor(fifelse(m > 1e-9, "Target highest", "Target tied or lower"), c("Target highest", "Target tied or lower"))]
    ggplot(d, aes(m, r, colour = hi)) + geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey45") +
      geom_point(position = position_jitter(width = 0, height = 0.15, seed = 6), size = 1.5, alpha = 0.8) +
      scale_colour_manual(values = c("Target highest" = NAVY, "Target tied or lower" = RED), name = NULL, drop = FALSE) +
      scale_x_continuous(limits = c(-50, 95), breaks = seq(-50, 75, 25), labels = brk) + labs(x = "Target score − next highest score (points)", y = NULL, title = title) +
      theme_nc("x") + theme(plot.title = element_markdown(size = 7, face = "bold", hjust = 0.5), legend.position = "bottom")
  }
  p <- (mp(h[, .(m, row)], "Alb-Cre;*Myc*, iC1", c("GSE215098", "This study")) | mp(c1[, .(m, row)], "*AK*, CMS4", c("Native colon", "Orthotopic"))) /
    (mp(b, "MMTV-PyMT, Basal", c("GSE223630", "GSE76772, 10 weeks", "GSE76772, 12 weeks")) |
       mp(k[, .(m, row)], "KPC, Classical", c("25 weeks", "Grade 2", "Grade 3", "Grade 4", "Implant, WT host", "Implant, C3-null host"))) +
    plot_layout(guides = "collect", heights = c(1, 1.5))
  save_fig(tags(p) & theme(legend.position = "bottom"), "Supplementary_Figure_1", 105)
}

## ---- Supplementary Fig. 2 -----------------------------------------------------------------------
if (want("Supplementary_Figure_2")) {
  q4 <- sd1[cancer == "CRC" & subtype == "CMS4", human_q25]
  dots <- function(d, yl, ref = NA) {
    ggplot(d, aes(x, y)) + {if (!is.na(ref)) geom_hline(yintercept = ref, linewidth = 0.3, linetype = "22", colour = "grey45")} +
      geom_point(position = position_jitter(width = 0.13, height = 0, seed = 4), size = 1.5, alpha = 0.75, colour = NAVY) +
      stat_summary(fun = median, geom = "errorbar", aes(ymin = after_stat(y), ymax = after_stat(y)), width = 0.45, linewidth = 0.6) +
      scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) + labs(x = NULL, y = yl) + theme_nc("y") + theme(axis.text.x = element_markdown(size = 6.2, lineheight = 1.05))
  }
  a <- sd13[cohort == "GSE112774" & group_or_model %chin% c("BT (Tumour)", "BTPRZ (Tumour)", "Normal colon (Normal colon)")]
  lv <- c("BT (Tumour)", "BTPRZ (Tumour)", "Normal colon (Normal colon)")
  ph <- a[, .(N = .N, pct = { p <- unique(published_phenotype); stopifnot(length(p) == 1L); if (grepl("desmoplasia [0-9]+%", p)) sub("^.*desmoplasia ([0-9]+%).*$", "\\1", p) else "–" }), by = group_or_model]
  ph <- ph[match(lv, group_or_model)]; stopifnot(ph$pct[1:2] != "–")
  a[, x := factor(group_or_model, lv, sprintf("%s (%d)<br>%s", c("*BT*", "*BTPRZ*", "Normal colon"), ph$N, ph$pct))][, y := score_4]
  b <- sd13[cohort == "GSE307773"]; nb <- b[, .N, by = group_or_model]; lb <- c("Apc", "AK", "BA", "BPA", "BPNA")
  b[, x := factor(group_or_model, lb, sprintf("*%s*<br>(%d)", lb, nb$N[match(lb, nb$group_or_model)]))][, y := score_4]
  cc <- sd13[cohort == "GSE298580"]
  cc[, `:=`(model = sub(" \\(.*", "", group_or_model), site = factor(fifelse(grepl("primary", group_or_model), "Primary", "Metastasis"), c("Primary", "Metastasis")))]
  cc[, model := factor(model, c("KPC", "G53D-KPC"))]
  stopifnot(cc[, .N, by = .(model, pair_or_animal_id)][N == 2L, .N] == 6L)
  fc <- ggplot(cc, aes(site, score_2, group = paste(model, pair_or_animal_id))) + geom_hline(yintercept = 50, linewidth = 0.3, linetype = "22", colour = "grey45") +
    geom_line(linewidth = 0.4, colour = "grey60") + geom_point(size = 1.6, colour = NAVY, alpha = 0.85) + facet_wrap(~model) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) + labs(x = NULL, y = "Classical score") + theme_nc("y")
  o <- sd13[cohort %chin% c("GSE164180", "GSE271004") & grepl("Deposited", group_or_model)]
  o[, org := sub(" .*", "", group_or_model)]; no <- o[, .N, by = .(cohort, org)]
  o[no, on = .(cohort, org), n := i.N]; o[, x := sprintf("%s<br>(%d)", org, n)][, y := score_2]
  fd <- dots(o, "Classical score", 50) + facet_wrap(~cohort, scales = "free_x")
  p <- (dots(a, "CMS4 score", q4) | dots(b, "CMS4 score", q4)) / (fc | fd)
  save_fig(tags(p), "Supplementary_Figure_2", 112)
}

## ---- Supplementary Fig. 3 -----------------------------------------------------------------------
if (want("Supplementary_Figure_3")) {
  a <- sd13[cohort == "GSE206068"]; lv <- c("B1/P", "B1/P/Rbf", "P/Rbf", "Normal gland")
  tx <- c("*B1/P*<br>HR−", "*B1/P/Rbf*<br>HR+", "*P/Rbf*<br>HR+", "Normal<br>gland"); n <- a[, .N, by = group_or_model]
  a[, x := factor(group_or_model, lv, sprintf("%s (%d)", tx, n$N[match(lv, n$group_or_model)]))]
  pa <- ggplot(a, aes(x, derived_metric, colour = x)) + geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 2), size = 1.6, alpha = 0.85) +
    stat_summary(fun = median, geom = "errorbar", aes(ymin = after_stat(y), ymax = after_stat(y)), width = 0.45, linewidth = 0.6, colour = "black") +
    scale_colour_manual(values = c(NAVY, RED, RED, "grey45"), guide = "none") + scale_y_continuous(breaks = seq(-60, 20, 20), labels = brk) +
    labs(x = NULL, y = "Relative luminal margin (points)") + theme_nc("y") + theme(axis.text.x = element_markdown(size = 6, lineheight = 1.05))
  m <- a[, .(Basal = median(score_1), `HER2-\nenriched` = median(score_2), `Luminal\nA` = median(score_3), `Luminal\nB` = median(score_4)), by = group_or_model]
  m <- melt(m, id.vars = "group_or_model", variable.name = "col", value.name = "score")
  m[, `:=`(block = fifelse(group_or_model == "Normal gland", "d_normal", "c_core"), row = factor(group_or_model, rev(lv), rev(c("*B1/P*", "*B1/P/Rbf*", "*P/Rbf*", "Normal gland"))))]
  pb <- heat(mark_top(m[, .(block, row, col, score)])) + theme(legend.position = "bottom", legend.key.width = unit(6, "mm"))
  s <- melt(sd13[cohort == "GSE31942", .(sample_id, Basal = score_1, `HER2-\nenriched` = score_2, `Luminal\nA` = score_3, `Luminal\nB` = score_4)], id.vars = "sample_id", variable.name = "x", value.name = "y")
  stopifnot(uniqueN(s$sample_id) == 5L)
  pc <- ggplot(s, aes(x, y)) + geom_point(position = position_jitter(width = 0.12, height = 0, seed = 2), size = 1.6, alpha = 0.8, colour = NAVY) +
    stat_summary(fun = median, geom = "errorbar", aes(ymin = after_stat(y), ymax = after_stat(y)), width = 0.45, linewidth = 0.6) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) + labs(x = NULL, y = "Gene-order score") + theme_nc("y")
  save_fig(tags((pa | pb | pc) + plot_layout(widths = c(1.1, 1.15, 0.95))), "Supplementary_Figure_3", 72)
}

## ---- Supplementary Fig. 4 -----------------------------------------------------------------------
if (want("Supplementary_Figure_4")) {
  t <- rd("Supplementary_Data_11_HCC_MultiTaxonomy_Summary.csv")
  to <- c("TCGA iCluster", "Hoshida", "Müller HuMo", "Lee Survival", "Woo CC-like"); stopifnot(setequal(to, unique(t$taxonomy)))
  ov <- unique(t[, .(taxonomy, n_holdout, AUROC = taxonomy_median_auc, Accuracy = taxonomy_holdout_acc / 100, `Random-pair AUROC` = neg_ctrl_rand_pairs_auc)])
  ov[, row := factor(taxonomy, rev(to), rev(sprintf("%s (%d)", to, ov$n_holdout[match(to, ov$taxonomy)])))]
  om <- melt(ov, id.vars = c("taxonomy", "n_holdout", "row"), variable.name = "k", value.name = "v")
  pa <- ggplot(om, aes(v, row, colour = k, shape = k)) + geom_vline(xintercept = 0.5, linewidth = 0.25, colour = "grey60") + geom_point(size = 2, position = position_dodge(width = 0.45)) +
    scale_colour_manual(values = c(AUROC = RED, Accuracy = NAVY, `Random-pair AUROC` = "grey60"), name = NULL) + scale_shape_manual(values = c(16, 17, 15), name = NULL) +
    scale_x_continuous(limits = c(0.45, 1.01), breaks = seq(0.5, 1, 0.1)) + labs(x = "Held-out TCGA-LIHC performance", y = NULL) + theme_nc("y") + theme(legend.position = "bottom")
  t[, short := c("TCGA iCluster" = "TCGA", Hoshida = "Hoshida", "Müller HuMo" = "Müller", "Lee Survival" = "Lee", "Woo CC-like" = "Woo")[taxonomy]]
  t[, lab := sprintf("%s (%s)", sub("^Lee_", "Lee ", subtype), short)]
  t <- t[order(match(taxonomy, to), -human_delta_TN)]; t[, row := factor(lab, rev(lab))]
  pb <- ggplot(t, aes(y = row)) + geom_segment(aes(x = mouse_N_median, xend = mouse_T_median, yend = row), linewidth = 0.8, colour = "#B8C4DC") +
    geom_errorbarh(aes(xmin = mouse_T_ci_lo, xmax = mouse_T_ci_hi), height = 0, linewidth = 0.3, colour = "grey20") +
    geom_point(aes(x = human_N_median, shape = "Human normal", colour = "Human normal"), size = 1.6) +
    geom_point(aes(x = human_T_median, shape = "Human tumour", colour = "Human tumour"), size = 1.5, stroke = 0.5) +
    geom_point(aes(x = mouse_N_median, shape = "Mouse normal", colour = "Mouse normal"), size = 1.6, stroke = 0.5, fill = "white") +
    geom_point(aes(x = mouse_T_median, shape = "Top mouse tumour", colour = "Top mouse tumour"), size = 1.8) +
    scale_shape_manual(values = c("Top mouse tumour" = 16, "Mouse normal" = 21, "Human tumour" = 4, "Human normal" = 17), name = NULL) +
    scale_colour_manual(values = c("Top mouse tumour" = NAVY, "Mouse normal" = NAVY, "Human tumour" = RED, "Human normal" = RED), name = NULL) +
    guides(shape = guide_legend(nrow = 2, byrow = TRUE), colour = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_x_continuous(limits = c(-1, 101), breaks = seq(0, 100, 25)) + labs(x = "Gene-order score", y = NULL) + theme_nc("y") + theme(legend.position = "bottom")
  u <- copy(t)[order(pten_difference_myc_negative_same_dose)]; u[, row := factor(lab, lab)]
  kl <- c("*MYC*-negative, same dose (4 versus 1 genotype)", "*MYC*-positive, different doses (3 versus 9 genotypes)")
  dc <- rd("Supplementary_Data_10i_GSE273806_DoseDesign.csv")[Ctnnb1 == TRUE]
  stopifnot(dc[MYC == FALSE][order(-Pten), identical(genotypes, c(4L, 1L)) && all(aav_cre_dose == "Low")],
            dc[MYC == TRUE][order(-Pten), identical(genotypes, c(3L, 9L)) && identical(aav_cre_dose, c("Ultra-low", "Low"))])
  ul <- rbind(u[, .(row, d = pten_difference_myc_negative_same_dose, k = kl[1])], u[, .(row, d = pten_difference_myc_positive_dose_confounded, k = kl[2])])
  ul[, k := factor(k, kl)]
  pc <- ggplot(ul, aes(d, row)) + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_segment(data = u, aes(x = pten_difference_myc_negative_same_dose, xend = pten_difference_myc_positive_dose_confounded, yend = row), linewidth = 0.5, colour = "grey75") +
    geom_point(aes(colour = k, shape = k), size = 1.8) +
    scale_colour_manual(values = setNames(c(NAVY, RED), kl), name = NULL) + scale_shape_manual(values = setNames(c(16, 17), kl), name = NULL) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
    scale_x_continuous(limits = c(-50, 55), breaks = seq(-40, 40, 20), labels = brk) +
    labs(x = "*Pten*-deleted − *Pten*-intact (points)", y = NULL) + theme_nc("y") +
    theme(axis.title.x = element_markdown(size = 7), legend.position = "bottom", legend.text = element_markdown(size = 6.2))
  cf <- rd("Supplementary_Data_11b_HCC_HuMo_Concordance.csv"); stopifnot(sum(cf$N) == 181L)
  cf[, `:=`(y = factor(GeneOrder_Call, c("Tie", paste0("HuMo", 4:1)), c("Tie (HuMo1 = HuMo2)", paste0("HuMo", 4:1))), x = factor(Published_HuMo, paste0("HuMo", 1:4)))]
  pd <- ggplot(cf, aes(x, y, fill = N)) + geom_tile(colour = "white", linewidth = 0.5) + geom_text(aes(label = N, colour = N >= 25), size = fs(6.5), family = "Arial", show.legend = FALSE) +
    scale_fill_gradientn(colours = SEQ, name = "Profiles") + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = "Published mouse label", y = "Locked panel call") + theme_nc() +
    theme(legend.position = "bottom", legend.key.width = unit(8, "mm"), legend.key.height = unit(2, "mm"), legend.title = element_text(vjust = 1, margin = margin(r = 4)))
  save_fig(tags((pa | pb) / (pc | pd) + plot_layout(heights = c(1, 1))), "Supplementary_Figure_4", 150)
}

## ---- Supplementary Fig. 5 -----------------------------------------------------------------------
if (want("Supplementary_Figure_5")) {
  pm <- rd("Supplementary_Data_6b_PRAD_PFS_SourceData.csv"); stopifnot(nrow(pm) == 333L, sum(pm$pfs_event) == 57L)
  sf <- survfit(Surv(pfs_time, pfs_event) ~ subtype, data = pm)
  k <- data.table(time = sf$time, surv = sf$surv, lo = sf$lower, hi = sf$upper, s = rep(sub("^subtype=", "", names(sf$strata)), sf$strata))
  k <- rbind(data.table(time = 0, surv = 1, lo = 1, hi = 1, s = paste0("mRNA", 1:3)), k)
  step <- k[order(s, time)][, .(time = c(rbind(time, shift(time, -1L, fill = NA)))[seq_len(2 * .N - 1L)], lo = rep(lo, each = 2)[seq_len(2 * .N - 1L)], hi = rep(hi, each = 2)[seq_len(2 * .N - 1L)]), by = s]
  pal <- c(mRNA1 = CYAN, mRNA2 = RED, mRNA3 = NAVY)
  xs <- scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 100), expand = expansion(add = c(4, 4)), oob = scales::oob_keep)
  pa <- ggplot(k, aes(time, surv, colour = s)) + geom_ribbon(data = step, aes(x = time, ymin = lo, ymax = hi, fill = s), inherit.aes = FALSE, alpha = 0.13) +
    geom_step(linewidth = 0.6) + scale_colour_manual(values = pal, name = NULL) + scale_fill_manual(values = pal, guide = "none") + xs +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) + labs(x = NULL, y = "Progression-free survival") + theme_nc() +
    theme(legend.position = "inside", legend.position.inside = c(0.12, 0.22))
  ss <- summary(sf, times = seq(0, 100, 25), extend = TRUE)
  rk <- data.table(time = ss$time, n = ss$n.risk, s = factor(sub("^subtype=", "", as.character(ss$strata)), paste0("mRNA", 3:1)))
  pb <- ggplot(rk, aes(time, s, label = n, colour = s)) + geom_text(size = fs(6.5), family = "Arial") + scale_colour_manual(values = pal, guide = "none") + xs +
    labs(x = "Months", y = "At risk") + theme_nc() + theme(panel.border = element_blank(), axis.ticks.y = element_blank())
  save_fig(pa / pb + plot_layout(heights = c(3.6, 1)), "Supplementary_Figure_5", 82, width = 120)
}
cat("done\n")

if (want("Supplementary_Figure_6")) {
  tru <- rd("Supplementary_Data_2e_LUAD_TRU_ReferencesByUnit.csv")
  candidates <- rd("Supplementary_Data_2f_LUAD_ProxProlifCandidates.csv")
  pairs <- rd("Supplementary_Data_6k_HCC_PairedPatients.csv")
  units <- c("Deposited", "Length_all", "Length_coding", "Count_proxy_all", "Count_proxy_coding", "Count_proxy_source")
  unit_names <- c("As deposited", "Length-normalised, all transcripts", "Length-normalised, coding transcripts",
                  "Count proxy, all transcripts", "Count proxy, coding transcripts",
                  "Count proxy, GSE164758 reported length")
  treatment <- function(u) factor(u, levels = rev(units), labels = rev(unit_names))
  tru[, method := treatment(units)]
  tru[, reference := paste0(reference_cohort, " (n = ", n_normal, ")")]
  dodge <- position_dodge(width = .48)
  a <- ggplot(tru, aes(difference, method, colour = reference, group = reference)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = .3) +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y", position = dodge, width = .25, linewidth = .5) +
    geom_point(position = dodge, size = 1.8) + scale_colour_manual(values = c(NAVY, TEAL)) +
    labs(x = "TRU score in tumour minus normal lung (points)", y = NULL, colour = "Normal lung") +
    theme_nc("x") + theme(legend.position = "bottom")

  shown <- candidates[model %chin% c("Kras;Trp53", "EGFR_L858R;Rb1;Trp53 (EGFR_ON)")]
  shown[, method := treatment(units)]
  shown[, label := fifelse(model == "Kras;Trp53", "Kras;Trp53", "EGFR-L858R;Rb1;Trp53 (EGFR on)")]
  cuts <- unique(candidates[, .(units, threshold = minimum_passing_score)])
  b <- ggplot(shown, aes(score, method, colour = label, shape = label)) +
    geom_point(data = cuts, aes(threshold, treatment(units)), inherit.aes = FALSE, shape = "|", size = 5, colour = "grey30") +
    geom_point(position = dodge, size = 2.3) +
    scale_colour_manual(values = c(TEAL, NAVY)) + scale_shape_manual(values = c(17, 16)) +
    labs(x = "Model median score", y = NULL, colour = NULL, shape = NULL) +
    theme_nc("x") + theme(legend.position = "bottom")

  counts <- pairs[, .(label = paste0(first(subtype), " (n = ", .N, ")")), by = subtype]
  pairs[counts, on = "subtype", group := i.label]
  c <- ggplot(pairs, aes(difference, group)) +
    geom_vline(xintercept = 0, linetype = 2, linewidth = .3) +
    geom_point(aes(shape = classifier_split), position = position_jitter(width = 0, height = .12, seed = 14), size = 2, alpha = .85, colour = NAVY) +
    scale_shape_manual(values = c("Training" = 1, "Held out" = 17), name = "Patient split") +
    stat_summary(fun = median, orientation = "y", geom = "point", shape = "|", size = 5, colour = RED) +
    scale_y_discrete(limits = rev(counts$label)) +
    labs(x = "Tumour minus paired liver score for the tumour subtype (points)", y = NULL) +
    theme_nc("x") + theme(legend.position = "bottom")
  save_fig(tags((a / b / c) + plot_layout(heights = c(1.2, 1.35, 1))), "Supplementary_Figure_6", 186)
}

