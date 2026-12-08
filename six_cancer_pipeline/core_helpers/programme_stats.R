## Statistics for the expression programmes (Fig. 7a and SD4c), used by run_expression_programmes.R.
## Each row of x is one programme in one matched pair of human subtype and mouse group. The calculations are the
## same as in the earlier scripts (v3, v5 and v7).
programme_stats <- function(x, sorted_cohort = "GSE84447") {
  lme_fit <- function(y, cancer) {
    d <- data.frame(y = y, cancer = cancer)
    tryCatch(summary(nlme::lme(y ~ 1, random = ~ 1 | cancer, data = d))$tTable[1, ], error = function(e) rep(NA_real_, 5))
  }
  by_cancer <- function(y, cancer) vapply(split(y, cancer), median, numeric(1))
  wilcox_p  <- function(y, cancer) round(suppressWarnings(wilcox.test(by_cancer(y, cancer))$p.value), 4)
  sign_p    <- function(y, cancer) round(binom.test(sum(by_cancer(y, cancer) < 0), 6, 0.5)$p.value, 4)
  one_per_group <- function(d) d[, .(o = mean(delta_mouse_minus_human), t = mean(delta_tpm), cancer = cancer[1L]), by = mouse_group_id]
  x <- copy(x)
  all_pairs <- x[, {
    ct <- suppressWarnings(cor.test(human_score, mouse_score, method = "spearman"))
    lo <- lme_fit(delta_mouse_minus_human, cancer); lt <- lme_fit(delta_tpm, cancer)
    g  <- one_per_group(.SD); go <- lme_fit(g$o, g$cancer); gt <- lme_fit(g$t, g$cancer)
    loco <- vapply(unique(cancer), function(k) cor(human_score[cancer != k], mouse_score[cancer != k], method = "spearman"), numeric(1))
    .(n_genes = median(n_genes_retained), spearman_rho = round(as.numeric(ct$estimate), 3), spearman_p = signif(ct$p.value, 3),
      loco_rho_range = sprintf("%.2f to %.2f", min(loco), max(loco)),
      median_human = round(median(human_score), 2), median_mouse_orig = round(median(mouse_score), 2),
      median_delta_orig = round(median(delta_mouse_minus_human), 2), n_lower19_orig = sum(delta_mouse_minus_human < 0),
      cancers_neg_orig = sum(by_cancer(delta_mouse_minus_human, cancer) < 0),
      cancer6_sign_p_orig = sign_p(delta_mouse_minus_human, cancer), cancer6_wilcox_p_orig = wilcox_p(delta_mouse_minus_human, cancer),
      lme_est_orig = round(lo[1], 2), lme_p_orig = signif(lo[5], 3), lme_dedup_p_orig = signif(go[5], 3),
      median_delta_tpm = round(median(delta_tpm), 2), n_lower19_tpm = sum(delta_tpm < 0),
      cancers_neg_tpm = sum(by_cancer(delta_tpm, cancer) < 0),
      cancer6_sign_p_tpm = sign_p(delta_tpm, cancer), cancer6_wilcox_p_tpm = wilcox_p(delta_tpm, cancer),
      lme_est_tpm = round(lt[1], 2), lme_p_tpm = signif(lt[5], 3),
      lme_dedup_est_tpm = round(gt[1], 2), lme_dedup_p_tpm = signif(gt[5], 3))
  }, by = tme_program, .SDcols = names(x)]
  without_sorted <- x[cohort != sorted_cohort][, {
    lt <- lme_fit(delta_tpm, cancer); g <- one_per_group(.SD); gt <- lme_fit(g$t, g$cancer)
    .(median_delta_tpm_noFACS = round(median(delta_tpm), 2), cancers_neg_tpm_noFACS = sum(by_cancer(delta_tpm, cancer) < 0),
      cancer6_wilcox_p_tpm_noFACS = wilcox_p(delta_tpm, cancer), lme_p_tpm_noFACS = signif(lt[5], 3), lme_dedup_p_tpm_noFACS = signif(gt[5], 3))
  }, by = tme_program, .SDcols = names(x)]
  merge(all_pairs, without_sorted, by = "tme_program", sort = FALSE)
}
