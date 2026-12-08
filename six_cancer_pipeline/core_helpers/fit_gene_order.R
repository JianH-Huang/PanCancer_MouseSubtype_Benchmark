rank_expression <- function(x) {
  stopifnot(!anyDuplicated(rownames(x)), all(is.finite(x)))
  result <- apply(x, 2L, rank, ties.method = "average") / nrow(x)
  dimnames(result) <- dimnames(x)
  result
}

ordering_frequency <- function(ranks, up, down) {
  counts <- matrix(0, length(up), length(down))
  for (i in seq_len(ncol(ranks))) {
    a <- ranks[up, i]
    b <- ranks[down, i]
    counts <- counts + outer(a, b, ">") + 0.5 * outer(a, b, "==")
  }
  counts / ncol(ranks)
}

find_pairs <- function(training, classes, candidates = 150L, target_pairs = 20L) {
  first <- classes[1L]
  second <- classes[2L]
  subsets <- lapply(training, function(x) {
    list(a = x$ranks[, x$meta$class == first, drop = FALSE], b = x$ranks[, x$meta$class == second, drop = FALSE])
  })
  stopifnot(all(vapply(subsets, function(x) min(ncol(x$a), ncol(x$b)) >= 6L, logical(1))))
  directions <- lapply(subsets, function(x) rowMeans(x$a) - rowMeans(x$b))
  strong_a <- Reduce(pmin, directions)
  strong_b <- Reduce(pmin, lapply(directions, function(x) -x))
  genes <- rownames(subsets[[1L]]$a)
  high <- which(strong_a > 0)
  low <- which(strong_b > 0)
  up <- genes[head(high[order(-strong_a[high], genes[high])], candidates)]
  down <- genes[head(low[order(-strong_b[low], genes[low])], candidates)]
  stopifnot(length(up) > 0L, length(down) > 0L, !any(up %in% down))
  comparison <- lapply(subsets, function(x) {
    a <- ordering_frequency(x$a, up, down)
    b <- ordering_frequency(x$b, up, down)
    list(a = a, b = b, delta = a - b)
  })
  worst <- Reduce(pmin, lapply(comparison, `[[`, "delta"))
  least_a <- Reduce(pmin, lapply(comparison, `[[`, "a"))
  most_b <- Reduce(pmax, lapply(comparison, `[[`, "b"))
  plausible <- which(least_a > .50 & most_b < .50 & worst >= .15, arr.ind = TRUE)
  if (!nrow(plausible)) stop("No portable gene ordering for ", first, " versus ", second)
  ranked <- data.table(gene_a = up[plausible[, 1L]], gene_b = down[plausible[, 2L]],
                       delta = worst[plausible], p_a_min = least_a[plausible], p_b_max = most_b[plausible])
  setorder(ranked, -delta, gene_a, gene_b)
  selected <- logical(nrow(ranked))
  used <- character()
  for (i in seq_len(nrow(ranked))) {
    if (ranked$gene_a[i] %in% used || ranked$gene_b[i] %in% used) next
    selected[i] <- TRUE
    used <- c(used, ranked$gene_a[i], ranked$gene_b[i])
    if (length(used) >= 2L * target_pairs) break
  }
  result <- ranked[selected][, `:=`(class_a = first, class_b = second)]
  if (nrow(result) < 5L) stop("Fewer than five non-overlapping pairs for ", first, " versus ", second)
  result
}

