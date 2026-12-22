# Data-quality checks.

#' Flag proteins that are either "on" or "off" in an animal, independent of genotype
#'
#' In a mixed-background colony, a strain polymorphism can remove a peptide
#' from detection or switch a gene's expression up or down, so a protein shows
#' two tight clusters of animals far apart with nothing in between. Such a
#' protein can look like a genotype effect by chance when only 5 animals per
#' group are compared.
#'
#' For each protein, the animals are sorted by abundance and the largest gap
#' between neighbours is found. The protein is flagged when that gap is at
#' least `min_gap` log2 units (4-fold by default), at least `min_n` animals sit
#' on each side, and the split is not simply age or genotype (it agrees with
#' neither in `max_agreement` or more of the animals).
#'
#' @param x log2 matrix, proteins in rows
#' @param samples sample table with `age` and `genotype`
#' @return data frame with one row per flagged protein: row index, gap,
#'   number of low animals, and number of low animals in each group
flag_on_off <- function(x, samples, min_gap = 2, min_n = 2, max_agreement = 0.9) {
  n <- ncol(x)
  agreement <- function(low, f) {
    # share of animals whose low/high status matches f (in the better orientation)
    lev <- levels(factor(f))
    best <- 0
    for (l in lev) {
      m <- mean((seq_len(n) %in% low) == (f == l))
      best <- max(best, m, 1 - m)
    }
    best
  }
  rows <- lapply(seq_len(nrow(x)), function(j) {
    v <- x[j, ]
    o <- order(v)
    d <- diff(v[o])
    k <- which.max(d)
    if (d[k] < min_gap || k < min_n || n - k < min_n) return(NULL)
    low <- o[seq_len(k)]
    if (agreement(low, samples$age) >= max_agreement || agreement(low, samples$genotype) >= max_agreement) return(NULL)
    counts <- table(factor(samples$group[low], levels = levels(samples$group)))
    data.frame(row = j, gap = unname(d[k]), n_low = k, t(as.matrix(counts)), check.names = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(data.frame(row = integer(0), gap = numeric(0), n_low = integer(0)))
  out[order(-out$gap), , drop = FALSE]
}
