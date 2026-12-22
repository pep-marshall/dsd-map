# Plotting helpers. Genotype is the one colour-coded variable throughout
# (validated categorical slots: WT blue, Dravet orange); age and diet are
# shown by shape or by panel.

genotype_colours <- c(WT = "#2a78d6", Dravet = "#eb6834")
ink <- c(primary = "#0b0b0b", secondary = "#52514e", muted = "#8a8984", grid = "#e4e3df")

theme_report <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = ink[["grid"]], linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = ink[["secondary"]]),
      axis.title = ggplot2::element_text(colour = ink[["secondary"]]),
      plot.title = ggplot2::element_text(colour = ink[["primary"]], face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = ink[["secondary"]]),
      legend.title = ggplot2::element_text(colour = ink[["secondary"]]),
      legend.text = ggplot2::element_text(colour = ink[["primary"]]),
      strip.text = ggplot2::element_text(colour = ink[["primary"]], face = "bold"),
      legend.position = "top"
    )
}

pc_label <- function(pca_result, k) sprintf("PC%d (%.0f%%)", k, 100 * pca_result$variance[k])

#' PCA score plot; colour = genotype, shape = `shape_by`
score_plot <- function(pca_result, shape_by = NULL, x = 1, y = 2, title = NULL) {
  d <- pca_result$scores
  d$.x <- d[[paste0("PC", x)]]
  d$.y <- d[[paste0("PC", y)]]
  mapping <- if (is.null(shape_by)) {
    ggplot2::aes(.x, .y, colour = genotype)
  } else {
    d$.shape <- d[[shape_by]]
    ggplot2::aes(.x, .y, colour = genotype, shape = .shape)
  }
  p <- ggplot2::ggplot(d, mapping) +
    ggplot2::geom_hline(yintercept = 0, colour = ink[["grid"]]) +
    ggplot2::geom_vline(xintercept = 0, colour = ink[["grid"]]) +
    ggplot2::geom_point(size = 3, stroke = 0.8) +
    ggplot2::scale_colour_manual(values = genotype_colours, name = "Genotype") +
    ggplot2::labs(x = pc_label(pca_result, x), y = pc_label(pca_result, y), title = title) +
    theme_report()
  if (!is.null(shape_by)) p <- p + ggplot2::scale_shape_manual(values = c(16, 17), name = tools::toTitleCase(shape_by))
  p
}

#' Scree plot: share of variance per component
scree_plot <- function(pca_result, n = 9, title = NULL) {
  n <- min(n, length(pca_result$variance))
  d <- data.frame(pc = factor(seq_len(n)), var = 100 * pca_result$variance[seq_len(n)])
  ggplot2::ggplot(d, ggplot2::aes(pc, var)) +
    ggplot2::geom_col(fill = genotype_colours[["WT"]], width = 0.7) +
    ggplot2::labs(x = "Principal component", y = "Variance explained (%)", title = title) +
    theme_report()
}

#' Volcano plot of one limma contrast; points at FDR < `fdr` are highlighted
volcano_plot <- function(tab, label_col, title = NULL, fdr = 0.05, n_labels = 10, labels = TRUE) {
  d <- tab
  d$significant <- factor(ifelse(d$adj.P.Val < fdr, sprintf("FDR < %g", fdr), "not significant"),
                          levels = c("not significant", sprintf("FDR < %g", fdr)))
  d$label <- d[[label_col]]
  d$hover <- sprintf("%s<br>log2FC %.2f<br>p %.2g<br>adj. p %.2g", d$label, d$logFC, d$P.Value, d$adj.P.Val)
  d <- d[order(d$significant), ]  # draw significant points last, on top
  p <- ggplot2::ggplot(d, ggplot2::aes(logFC, -log10(P.Value), text = hover)) +
    ggplot2::geom_vline(xintercept = 0, colour = ink[["grid"]]) +
    ggplot2::geom_point(ggplot2::aes(colour = significant), size = 1.4, alpha = 0.85) +
    ggplot2::scale_colour_manual(values = stats::setNames(c("#c9c8c3", genotype_colours[["Dravet"]]), levels(d$significant)),
                                 name = NULL, drop = FALSE) +
    ggplot2::labs(x = "log2 fold change (Dravet / WT)", y = "-log10 p", title = title) +
    theme_report()
  if (labels) {
    sig <- d$adj.P.Val < fdr
    top <- utils::head(d[sig, ][order(d$P.Value[sig]), ], n_labels)
    p <- p + ggrepel::geom_text_repel(data = top, ggplot2::aes(label = label), size = 3,
                                      colour = ink[["primary"]], max.overlaps = Inf, min.segment.length = 0)
  }
  p
}

#' Interactive version of a volcano plot: hover shows the feature and statistics
interactive_volcano <- function(tab, label_col, title = NULL, fdr = 0.05) {
  p <- volcano_plot(tab, label_col, title = title, fdr = fdr, labels = FALSE)
  plotly::config(plotly::ggplotly(p, tooltip = "text"), displaylogo = FALSE)
}

#' How many pathways each method calls significant when the genotype labels are
#' shuffled, with the count for the true labels marked
calibration_plot <- function(null_tab, title = NULL) {
  d <- null_tab[!null_tab$mirror_of_true, ]
  long <- rbind(
    data.frame(method = "camera (fixed inter-protein correlation)", n = d$camera_fdr05, true = d$true_labels),
    data.frame(method = "Permutation test (this report)", n = d$permutation_test_q05, true = d$true_labels)
  )
  ggplot2::ggplot(long[!long$true, ], ggplot2::aes(n)) +
    ggplot2::geom_histogram(bins = 30, fill = "#86b6ef", colour = "white", linewidth = 0.2) +
    ggplot2::geom_vline(data = long[long$true, ], ggplot2::aes(xintercept = n),
                        colour = genotype_colours[["Dravet"]], linewidth = 1) +
    ggplot2::facet_wrap(~ method, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = "Pathways called significant (FDR < 0.05)", y = "Relabellings", title = title) +
    theme_report()
}

#' Horizontal bar chart of the strongest loadings on one component
loadings_plot <- function(load_tab, title = NULL) {
  d <- load_tab
  d$feature <- factor(d$feature, levels = rev(d$feature))
  d$sign <- ifelse(d$loading > 0, "positive", "negative")
  ggplot2::ggplot(d, ggplot2::aes(loading, feature, fill = sign)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_vline(xintercept = 0, colour = ink[["muted"]]) +
    ggplot2::scale_fill_manual(values = c(positive = "#86b6ef", negative = "#1c5cab"), guide = "none") +
    ggplot2::labs(x = "Loading", y = NULL, title = title) +
    theme_report()
}
