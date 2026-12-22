# Principal component analysis and PERMANOVA.

#' PCA on standardised features
#'
#' Each feature (protein or metabolite) is centred and scaled to unit variance,
#' so abundant features do not dominate. Input must be complete (no NA).
#'
#' @param x features x samples, log scale
#' @return list with `pca` (prcomp object), `scores` (samples + PC columns) and
#'   `variance` (proportion explained per PC)
run_pca <- function(x, samples, n_pc = 5) {
  stopifnot(!anyNA(x), ncol(x) == nrow(samples))
  p <- stats::prcomp(t(x), center = TRUE, scale. = TRUE)
  n_pc <- min(n_pc, ncol(p$x))
  scores <- cbind(samples, as.data.frame(p$x[, seq_len(n_pc), drop = FALSE]))
  variance <- p$sdev^2 / sum(p$sdev^2)
  list(pca = p, scores = scores, variance = variance)
}

#' PERMANOVA on the same standardised features the PCA uses
#'
#' Tests whether samples differ by group in multivariate space (Euclidean
#' distance between standardised profiles). Terms are tested sequentially.
run_permanova <- function(x, samples, rhs, permutations = 9999, seed = 1) {
  stopifnot(!anyNA(x))
  d <- stats::dist(scale(t(x)))
  set.seed(seed)
  res <- vegan::adonis2(stats::as.formula(paste("d ~", rhs)), data = samples,
                        permutations = permutations, by = "terms")
  out <- as.data.frame(res)
  out$term <- rownames(out)
  rownames(out) <- NULL
  out[, c("term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)")]
}

#' Features with the largest absolute loadings on one principal component
top_loadings <- function(pca_result, features, pc = 1, n = 15, label_col) {
  rot <- pca_result$pca$rotation[, pc]
  o <- order(abs(rot), decreasing = TRUE)[seq_len(n)]
  data.frame(
    feature = features[[label_col]][o],
    loading = unname(rot[o]),
    contribution_pct = 100 * unname(rot[o])^2
  )
}
