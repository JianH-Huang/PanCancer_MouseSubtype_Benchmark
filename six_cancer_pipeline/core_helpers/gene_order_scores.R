votes <- function(ranks, panel, classes) {
  scores <- matrix(0, ncol(ranks), length(classes), dimnames = list(colnames(ranks), classes))
  for (pair in split(panel, by = c("class_a", "class_b"), keep.by = TRUE)) {
    a <- ranks[pair$gene_a, , drop = FALSE]
    b <- ranks[pair$gene_b, , drop = FALSE]
    vote <- colMeans((a > b) + .5 * (a == b))
    scores[, pair$class_a[1L]] <- scores[, pair$class_a[1L]] + vote
    scores[, pair$class_b[1L]] <- scores[, pair$class_b[1L]] + (1 - vote)
  }
  100 * scores / (length(classes) - 1L)
}

predict_votes <- function(scores) {
  maximum <- apply(scores, 1L, max)
  top <- max.col(scores, ties.method = "first")
  tied <- rowSums(abs(scores - maximum) < 1e-9) > 1L
  ifelse(tied, "Tie", colnames(scores)[top])
}

class_auc <- function(score, positive) {
  n <- sum(positive)
  (sum(rank(score)[positive]) - n * (n + 1) / 2) / (n * sum(!positive))
}
