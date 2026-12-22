# Differential abundance with limma.

#' Fit the proteome model: one limma model across all 20 animals
#'
#' Four groups (genotype x age) share one variance estimate per protein, which
#' doubles the residual degrees of freedom compared with analysing each age
#' separately (16 instead of 8). eBayes uses an intensity-dependent prior
#' (trend = TRUE), because in mass spectrometry low-intensity proteins are
#' noisier, and robust = TRUE so single extreme proteins do not distort it.
fit_proteome_model <- function(x, samples) {
  group <- samples$group
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  contrasts <- limma::makeContrasts(
    Dravet_vs_WT_2w = Dravet_2w - WT_2w,
    Dravet_vs_WT_4w = Dravet_4w - WT_4w,
    Genotype_x_age  = (Dravet_4w - WT_4w) - (Dravet_2w - WT_2w),
    Age_in_WT       = WT_4w - WT_2w,
    levels = design
  )
  fit <- limma::lmFit(x, design)
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, contrasts), trend = TRUE, robust = TRUE)
  list(fit = fit2, design = design, contrasts = contrasts)
}

#' Fit the metabolome model for one tissue: genotype x diet, adjusted for sex
fit_metabolome_model <- function(x, samples) {
  group <- samples$group
  sex <- samples$sex
  design <- stats::model.matrix(~ 0 + group + sex)
  colnames(design) <- c(levels(group), "sex_male")
  contrasts <- limma::makeContrasts(
    Genotype        = (Dravet_CD + Dravet_KD - WT_CD - WT_KD) / 2,
    Diet            = (WT_KD + Dravet_KD - WT_CD - Dravet_CD) / 2,
    Genotype_x_diet = (Dravet_KD - Dravet_CD) - (WT_KD - WT_CD),
    Genotype_in_CD  = Dravet_CD - WT_CD,
    Diet_in_WT      = WT_KD - WT_CD,
    Diet_in_Dravet  = Dravet_KD - Dravet_CD,
    levels = design
  )
  fit <- limma::lmFit(x, design)
  fit2 <- limma::eBayes(limma::contrasts.fit(fit, contrasts), robust = TRUE)
  list(fit = fit2, design = design, contrasts = contrasts)
}

#' Results table for one contrast, joined to feature annotation
#'
#' P-values are adjusted with Benjamini-Hochberg within the contrast.
de_table <- function(model, coef, features) {
  tt <- limma::topTable(model$fit, coef = coef, number = Inf, sort.by = "none", adjust.method = "BH")
  out <- cbind(features, tt[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")])
  rownames(out) <- NULL
  out[order(out$P.Value), ]
}

#' Number of features significant at a given FDR, by direction
count_significant <- function(tab, fdr = 0.05) {
  sig <- tab$adj.P.Val < fdr
  c(total = sum(sig), up = sum(sig & tab$logFC > 0), down = sum(sig & tab$logFC < 0))
}
