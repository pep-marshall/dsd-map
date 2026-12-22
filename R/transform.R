# Transformations shared by the proteome and metabolome.

#' log2-transform intensities, refusing data that already look logged
#'
#' Mass spectrometry intensities are in the thousands to billions. If the
#' largest value is below 100 the data are almost certainly already on a log
#' scale, and transforming again would be an error, so the function stops.
log2_intensities <- function(x) {
  if (any(x <= 0, na.rm = TRUE)) {
    stop("Non-positive values found; set zeros to NA before log-transforming.")
  }
  if (max(x, na.rm = TRUE) < 100) {
    stop("Values look already log-transformed (maximum < 100); refusing to log2 twice.")
  }
  log2(x)
}

#' Centre each sample (column) on its median, on the log scale
#'
#' Subtracts each column's median and adds back the mean of the medians, so
#' values stay on a familiar log2-intensity scale and all columns end up with
#' the same median.
median_centre <- function(x) {
  med <- apply(x, 2, stats::median, na.rm = TRUE)
  sweep(x, 2, med) + mean(med)
}

#' Replace missing values in each row with half the row's minimum (log scale:
#' minimum minus 1), for methods such as PCA that cannot handle missing values.
#' Missing values in untargeted metabolomics are mostly below the detection
#' limit, so a low value is a better guess than the mean.
impute_half_min <- function(logx) {
  t(apply(logx, 1, function(r) {
    r[is.na(r)] <- min(r, na.rm = TRUE) - 1
    r
  }))
}
