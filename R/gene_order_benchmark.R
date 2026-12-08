# PanCancer Mouse-Human Subtype Matching Benchmark: R Gene-Order & Two-Reference Module
# Clean, self-contained implementation for GitHub / Zenodo release.

suppressPackageStartupMessages(library(data.table))

#' Convert each sample's expression vector to within-sample fractional percentile ranks [0, 1].
rank_percentiles <- function(mat) {
  stopifnot(is.matrix(mat), nrow(mat) > 1L, ncol(mat) > 0L)
  out <- apply(mat, 2L, function(x) {
    ok <- !is.na(x)
    r <- rep(NA_real_, length(x))
    if (sum(ok) > 1L) r[ok] <- (rank(x[ok], ties.method = "average") - 1) / (sum(ok) - 1)
    r
  })
  rownames(out) <- rownames(mat)
  colnames(out) <- colnames(mat)
  out
}

#' Normalize locked-panel column names so both bundled CSVs (class_a, class_b, gene_a, gene_b)
#' and legacy column names (contrast_high, contrast_low, gene_high, gene_low) work seamlessly.
normalize_panel_schema <- function(panel) {
  dt <- as.data.table(panel)
  if (all(c("class_a", "class_b", "gene_a", "gene_b") %chin% names(dt))) {
    return(dt)
  }
  if (all(c("contrast_high", "contrast_low", "gene_high", "gene_low") %chin% names(dt))) {
    setnames(dt,
             old = c("contrast_high", "contrast_low", "gene_high", "gene_low"),
             new = c("class_a", "class_b", "gene_a", "gene_b"))
    return(dt)
  }
  stop("Locked panel must contain columns (class_a, class_b, gene_a, gene_b) or (contrast_high, contrast_low, gene_high, gene_low).")
}

#' Fit pairwise gene-order (top-scoring pair) panels from labelled human discovery profiles.
#' Uses the exact tie-consistent half-vote ordering rule: P(r_a > r_b) + 0.5 * P(r_a == r_b).
#'
#' @param expr Numeric matrix (genes x samples), restricted to 1:1 human-mouse orthologues.
#' @param labels Character vector of human subtype labels matching colnames(expr).
#' @param n_pairs Number of non-overlapping gene pairs per pairwise subtype contrast (default 20).
#' @param max_candidates Maximum top/bottom mean-rank-difference genes tested per direction.
#' @param min_margin Minimum between-class ordering frequency difference (default 0.15).
fit_gene_order_panel <- function(expr, labels, n_pairs = 20L, max_candidates = 150L, min_margin = 0.15) {
  stopifnot(ncol(expr) == length(labels))
  rp <- rank_percentiles(expr)
  classes <- sort(unique(as.character(labels)))
  contrasts <- utils::combn(classes, 2L, simplify = FALSE)
  panel_list <- vector("list", length(contrasts))

  for (idx in seq_along(contrasts)) {
    c1 <- contrasts[[idx]][1L]
    c2 <- contrasts[[idx]][2L]
    i1 <- which(labels == c1)
    i2 <- which(labels == c2)
    diff_rank <- rowMeans(rp[, i1, drop = FALSE], na.rm = TRUE) -
                 rowMeans(rp[, i2, drop = FALSE], na.rm = TRUE)
    ord <- order(diff_rank, decreasing = TRUE)
    up_genes <- rownames(rp)[head(ord, min(max_candidates, length(ord)))]
    dn_genes <- rownames(rp)[tail(ord, min(max_candidates, length(ord)))]

    cand <- expand.grid(gene_a = up_genes, gene_b = dn_genes, stringsAsFactors = FALSE)
    cand <- cand[cand$gene_a != cand$gene_b, , drop = FALSE]

    a1 <- rp[cand$gene_a, i1, drop = FALSE]; b1 <- rp[cand$gene_b, i1, drop = FALSE]
    a2 <- rp[cand$gene_a, i2, drop = FALSE]; b2 <- rp[cand$gene_b, i2, drop = FALSE]
    p1 <- rowMeans((a1 > b1) + 0.5 * (a1 == b1), na.rm = TRUE)
    p2 <- rowMeans((a2 > b2) + 0.5 * (a2 == b2), na.rm = TRUE)
    keep <- which(p1 > 0.5 & p2 < 0.5 & (p1 - p2) >= min_margin)
    if (length(keep) == 0L) stop(sprintf("No eligible gene pairs for %s vs %s", c1, c2))

    dt <- data.table(class_a = c1, class_b = c2,
                     gene_a = cand$gene_a[keep], gene_b = cand$gene_b[keep],
                     p_a = p1[keep], p_b = p2[keep], delta = p1[keep] - p2[keep])
    setorder(dt, -delta, gene_a, gene_b)

    used <- character(0)
    chosen <- integer(0)
    for (r in seq_len(nrow(dt))) {
      g1 <- dt$gene_a[r]; g2 <- dt$gene_b[r]
      if (!(g1 %chin% used) && !(g2 %chin% used)) {
        chosen <- c(chosen, r)
        used <- c(used, g1, g2)
        if (length(chosen) >= n_pairs) break
      }
    }
    panel_list[[idx]] <- dt[chosen]
  }
  rbindlist(panel_list)
}

#' Score expression profiles (human holdouts or mouse models) with a locked gene-order panel.
#' Accepts bundled locked_panels/*.csv directly (class_a, class_b, gene_a, gene_b).
#'
#' A gene pair counts for a sample only if both genes are in the matrix and neither value is missing.
#' A subtype score needs every contrast that involves the subtype. If a sample has fewer than `min_pairs`
#' usable pairs in a contrast, the scores of both subtypes in it are NA, and so are top_score, n_top and
#' preferred. Scores are never averaged over the remaining contrasts.
#'
#' @param expr Numeric matrix (genes x samples) with gene names as row names.
#' @param panel Locked panel (data.frame or data.table).
#' @param min_pairs Usable pairs required in each contrast (default 1). No minimum has been validated, so
#'   check coverage_status and min_pairs_per_contrast before using scores from incomplete panels.
#' @return A data.table with a 0-100 score for each subtype, top_score, n_top, preferred ("Tie" if tied), and
#'   four coverage columns:
#'   pairs_evaluated: usable pairs in this sample
#'   pairs_in_panel: pairs in the panel
#'   min_pairs_per_contrast: usable pairs in the contrast that has the fewest
#'   coverage_status: "complete", "partial" (some pairs missing) or "missing_contrast" (some scores are NA)
score_gene_order_panel <- function(expr, panel, min_pairs = 1L) {
  stopifnot(is.matrix(expr), !is.null(rownames(expr)), length(min_pairs) == 1L, min_pairs >= 1L)
  pdt <- normalize_panel_schema(panel)
  classes <- sort(unique(c(pdt$class_a, pdt$class_b)))
  avail <- pdt$gene_a %chin% rownames(expr) & pdt$gene_b %chin% rownames(expr)
  if (!any(avail)) stop("No gene pairs from the locked panel are present in expr.")

  contrasts <- unique(pdt[, .(class_a, class_b)])    # every contrast in the panel, even if its genes are absent
  n_samp <- ncol(expr)
  samples <- if (is.null(colnames(expr))) paste0("sample_", seq_len(n_samp)) else colnames(expr)
  votes <- matrix(0, nrow = n_samp, ncol = length(classes), dimnames = list(samples, classes))
  denom <- setNames(rep(0, length(classes)), classes)
  usable <- matrix(0, nrow = n_samp, ncol = nrow(contrasts))

  for (r in seq_len(nrow(contrasts))) {
    c1 <- contrasts$class_a[r]; c2 <- contrasts$class_b[r]
    sub <- pdt[avail & pdt$class_a == c1 & pdt$class_b == c2]
    x1 <- expr[sub$gene_a, , drop = FALSE]
    x2 <- expr[sub$gene_b, , drop = FALSE]
    usable[, r] <- colSums(!is.na(x1) & !is.na(x2))
    v1 <- colSums((x1 > x2) + 0.5 * (x1 == x2), na.rm = TRUE) / usable[, r]
    v1[usable[, r] < min_pairs] <- NA_real_
    votes[, c1] <- votes[, c1] + v1
    votes[, c2] <- votes[, c2] + (1 - v1)
    denom[c1] <- denom[c1] + 1
    denom[c2] <- denom[c2] + 1
  }
  for (cl in classes) votes[, cl] <- 100 * votes[, cl] / denom[cl]

  scored <- rowSums(is.na(votes)) == 0L
  best <- ifelse(scored, apply(votes, 1L, max), NA_real_)
  n_best <- ifelse(scored, rowSums(abs(votes - best) < 1e-9), NA_integer_)
  first_best <- apply(votes, 1L, function(v) if (anyNA(v)) NA_integer_ else which.max(v))

  dt <- as.data.table(votes, keep.rownames = "sample")
  dt[, top_score := unname(best)]
  dt[, n_top := as.integer(n_best)]
  dt[, preferred := ifelse(n_top == 1L, classes[first_best], "Tie")]
  dt[, pairs_evaluated := as.integer(rowSums(usable))]
  dt[, pairs_in_panel := nrow(pdt)]
  dt[, min_pairs_per_contrast := as.integer(apply(usable, 1L, min))]
  dt[, coverage_status := fcase(!scored, "missing_contrast", pairs_evaluated < pairs_in_panel, "partial", default = "complete")]
  if (any(dt$coverage_status != "complete")) {
    warning(sprintf("Incomplete panel coverage: %d of %d samples are partial and %d have a missing contrast. Check coverage_status.",
                    sum(dt$coverage_status == "partial"), n_samp, sum(dt$coverage_status == "missing_contrast")), call. = FALSE)
  }
  dt[]
}

#' Evaluate candidate mouse models on two explicit reference axes:
#'   tumour_minus_normal = mouse tumour median - matched-organ normal mouse tissue median
#'   proximity           = mouse tumour median - held-out human target subtype median
evaluate_two_axis <- function(mouse_group_median, normal_median, human_median,
                              min_diff = 20, min_proximity = -20, tol = 1e-9) {
  dtn  <- mouse_group_median - normal_median
  prox <- mouse_group_median - human_median
  data.table(
    tumour_minus_normal = dtn,
    proximity = prox,
    meets_fixed_20_20 = (dtn >= min_diff - tol) & (prox >= min_proximity - tol)
  )
}


#' Map a mouse gene-symbol expression matrix (genes x samples) to human 1:1 orthologue symbols
#' using bundled R/panel_mouse_human_orthologues.csv (averaging duplicate rows).
#' Matrices already indexed by human symbols pass through unchanged.
map_mouse_to_human_symbols <- function(expr, orth_file = NULL) {
  stopifnot(is.matrix(expr), !is.null(rownames(expr)))
  if (is.null(orth_file)) {
    cand <- c("R/panel_mouse_human_orthologues.csv", "../R/panel_mouse_human_orthologues.csv")
    hit <- cand[file.exists(cand)]
    if (!length(hit)) stop("Provide path to panel_mouse_human_orthologues.csv in orth_file.")
    orth_file <- hit[1L]
  }
  mp <- data.table::fread(orth_file)
  rn <- trimws(rownames(expr))
  upper_rn <- toupper(rn)
  human_set <- unique(mp$human_symbol)
  mouse_lut <- setNames(mp$human_symbol, tolower(mp$mouse_symbol))
  mapped <- ifelse(rn %chin% human_set, rn,
            ifelse(upper_rn %chin% human_set, upper_rn, unname(mouse_lut[tolower(rn)])))
  keep <- !is.na(mapped) & nzchar(mapped)
  if (!any(keep)) stop("No row names matched human or mouse panel orthologues.")
  sub_mat <- expr[keep, , drop = FALSE]
  syms <- mapped[keep]
  if (anyDuplicated(syms)) {
    summed <- rowsum(sub_mat, syms, na.rm = FALSE)
    counts <- as.numeric(table(syms)[rownames(summed)])
    return(summed / counts)
  }
  rownames(sub_mat) <- syms
  sub_mat
}
