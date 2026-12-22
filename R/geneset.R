# Pathway analysis calibrated by permuting sample labels.
#
# Why: proteins in a pathway rise and fall together across animals. Tests that
# treat them as independent (gene-permutation GSEA, or camera with a small fixed
# inter-protein correlation) then overstate significance. Shuffling the
# genotype labels and repeating the whole analysis keeps the correlation between
# proteins intact, so the shuffled results show what "no genotype effect" looks
# like for this dataset. With 5 + 5 animals there are choose(10, 5) = 252 ways
# to assign the labels; all of them are used, so the test is exact.

#' Index of each pathway's members among the analysed features
#'
#' @param sets long table with pathway_id, pathway_name, uniprot_accession
#' @param feature_ids accessions in the row order of the data matrix
build_set_index <- function(sets, feature_ids, min_size = 10, max_size = 500) {
  members <- split(sets$uniprot_accession, sets$pathway_id)
  idx <- lapply(members, function(a) which(feature_ids %in% a))
  size <- lengths(idx)
  idx <- idx[size >= min_size & size <= max_size]
  attr(idx, "pathway_name") <- sets$pathway_name[match(names(idx), sets$pathway_id)]
  idx
}

#' Competitive set score: mean moderated t of the set minus the mean over all
#' features. Positive = the set as a whole is more increased than average.
competitive_scores <- function(t, idx) {
  vapply(idx, function(i) mean(t[i]), numeric(1)) - mean(t)
}

#' All ways of assigning `n_case` of `n` samples to the case group
all_relabellings <- function(n, n_case) utils::combn(n, n_case)

#' Exact permutation test of pathway scores for the Dravet-vs-WT contrast at one age
#'
#' For every relabelling of the animals at `age` (the other age is left as it
#' is), the whole limma model is refitted and every pathway scored. A pathway's
#' p-value is the share of relabellings scoring at least as extreme as the true
#' labels (two-sided; the true labelling is included). P-values are then
#' adjusted with Benjamini-Hochberg across pathways.
#'
#' Also records, for every relabelling, how many pathways reach FDR < 0.05 with
#' this test and with limma::camera at its default fixed correlation (0.01),
#' which shows how each method behaves when there is no real effect.
#'
#' @return list with `results` (one row per pathway) and `null` (one row per relabelling)
permutation_pathway_test <- function(x, samples, age, idx, coef, fit_fun = fit_proteome_model) {
  in_age <- which(samples$age == age)
  is_case <- samples$genotype[in_age] == "Dravet"
  combos <- all_relabellings(length(in_age), sum(is_case))
  true_col <- which(apply(combos, 2, function(cmb) setequal(cmb, which(is_case))))
  stopifnot(length(true_col) == 1)

  relabel <- function(cmb) {
    s <- samples
    g <- rep("WT", length(in_age))
    g[cmb] <- "Dravet"
    s$genotype[in_age] <- factor(g, levels = levels(samples$genotype))
    s$group <- factor(paste(s$genotype, sub(" weeks", "w", s$age), sep = "_"), levels = levels(samples$group))
    s
  }

  scores <- matrix(NA_real_, nrow = length(idx), ncol = ncol(combos))
  camera_n <- integer(ncol(combos))
  for (r in seq_len(ncol(combos))) {
    m <- fit_fun(x, relabel(combos[, r]))
    scores[, r] <- competitive_scores(m$fit$t[, coef], idx)
    cam <- limma::camera(x, idx, design = m$design, contrast = m$contrasts[, coef])
    camera_n[r] <- sum(cam$FDR < 0.05)
  }

  perm_p <- function(r) rowMeans(abs(scores) >= abs(scores[, r]) - 1e-12)
  p <- perm_p(true_col)
  q <- stats::p.adjust(p, method = "BH")

  m_true <- fit_fun(x, samples)
  lfc <- m_true$fit$coefficients[, coef]
  results <- data.frame(
    pathway_id = names(idx),
    pathway = attr(idx, "pathway_name"),
    n_proteins = lengths(idx),
    mean_logFC = vapply(idx, function(i) mean(lfc[i]), numeric(1)),
    score = scores[, true_col],
    z = (scores[, true_col] - rowMeans(scores)) / apply(scores, 1, stats::sd),
    p = p,
    q = q
  )
  results$direction <- ifelse(results$score > 0, "Higher in Dravet", "Lower in Dravet")
  results <- results[order(results$p, -abs(results$z)), ]
  rownames(results) <- NULL

  # with equal group sizes, swapping every label gives the same split with the
  # sign reversed; it is not a "random" relabelling, so flag it
  mirror_col <- which(apply(combos, 2, function(cmb) setequal(cmb, which(!is_case))))
  null <- data.frame(
    relabelling = seq_len(ncol(combos)),
    true_labels = seq_len(ncol(combos)) == true_col,
    mirror_of_true = seq_len(ncol(combos)) %in% mirror_col,
    permutation_test_q05 = vapply(seq_len(ncol(combos)), function(r) sum(stats::p.adjust(perm_p(r), "BH") < 0.05), integer(1)),
    camera_fdr05 = camera_n
  )
  list(results = results, null = null, n_relabellings = ncol(combos), min_p = 2 / ncol(combos))
}
